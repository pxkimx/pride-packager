"""Tests for server/vocab.py (offline lists, ranking, PX / SDRF formats, mapping helpers, offline behaviour)."""
from __future__ import annotations

import json
import socket
import sys
import time
import urllib.request
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from server import vocab  # noqa: E402

KEYS = {"cv", "accession", "name", "label", "synonyms", "extra"}


@pytest.fixture(scope="module", autouse=True)
def _loaded():
    vocab.preload()


def accs(kind, q, n=10, **kw):
    return [t["accession"] for t in vocab.search(kind, q, n, **kw)]


# ---------------------------------------------------------------- bundled data
@pytest.mark.parametrize("kind,minimum", [("species", 2000), ("tissue", 5000), ("cell_type", 2500), ("disease", 10000),
                                          ("instrument", 400), ("modification", 3000), ("experiment_type", 20),
                                          ("quantification", 20)])
def test_lists_present_and_well_formed(kind, minimum):
    obj = json.loads((vocab.DATA / f"{kind}.json").read_text())
    assert obj["count"] == len(obj["terms"]) >= minimum
    for t in obj["terms"][:50] + obj["terms"][-50:]:
        assert set(t) == KEYS
        assert isinstance(t["synonyms"], list) and isinstance(t["extra"], dict)


def test_px_tool_lists_are_all_offered():
    px = json.loads((vocab.DATA / "px_tool_lists.json").read_text())["lists"]
    pairs = {"msmethod": "experiment_type", "quantification": "quantification", "instrument": "instrument",
             "modification": "modification", "tissue": "tissue", "celltype": "cell_type", "disease": "disease",
             "species": "species"}
    for lst, kind in pairs.items():
        for cv, acc, name, _label in px[lst]:
            t = vocab.lookup(kind, acc)
            assert t is not None, (kind, acc)
            assert t["cv"] == cv
            if kind in ("experiment_type", "quantification", "species", "disease"):
                assert t["name"] == name            # exactly what the tool writes
            assert t["extra"].get("px_tool")


def test_info_has_versions():
    i = vocab.info()
    assert i["px_tool"]["version"]
    assert i["instrument"]["psi-ms"] and i["modification"]["psi-mod"]


# ---------------------------------------------------------------- ranking
def test_rank_species():
    assert accs("species", "human")[0] == "9606"
    assert accs("species", "Homo sapiens")[0] == "9606"
    assert accs("species", "9606") == ["9606"]
    assert accs("species", "NCBITaxon:9606")[0] == "9606"
    assert accs("species", "mouse")[0] == "10090"
    assert accs("species", "yeast")[0] == "4932"
    assert accs("species", "zebrafish")[0] == "7955"
    assert accs("species", "fly")[0] == "7227"
    assert accs("species", "worm")[0] == "6239"
    assert accs("species", "arabidopsis")[0] == "3702"
    assert accs("species", "E. coli K-12")[0] == "83333"
    assert "511145" in accs("species", "MG1655")


def test_anaerococcus_prevotii_both_levels():
    got = accs("species", "Anaerococcus prevotii")
    assert got[:2] == ["33034", "525919"]
    strain = vocab.lookup("species", "525919")
    assert strain["extra"]["ncbi_name"] == "Anaerococcus prevotii DSM 20548"
    assert strain["extra"]["parent"] == 33034
    assert "Anaerococcus prevotii DSM 20548" in strain["synonyms"]
    assert vocab.lookup("species", "33034")["name"] == "Anaerococcus prevotii"
    assert accs("species", "DSM 20548")[0] == "525919"


def test_rank_instrument():
    assert accs("instrument", "astral")[0] == "MS:1003378"
    assert accs("instrument", "Orbitrap Astral")[0] == "MS:1003378"
    assert accs("instrument", "MS:1003378") == ["MS:1003378"]
    assert accs("instrument", "q exactive")[0] == "MS:1001911"
    assert accs("instrument", "exploris")[0] == "MS:1003028"         # most used Exploris first
    assert accs("instrument", "timstof pro 2")[0] == "MS:1003230"


def test_rank_modification():
    got = accs("modification", "oxidation")
    assert got[0] == "UNIMOD:35" and "MOD:00719" in got[:5]
    assert accs("modification", "Oxidation")[0] == "UNIMOD:35"
    assert accs("modification", "UNIMOD:35")[0] == "UNIMOD:35"
    assert accs("modification", "UniMod:35")[0] == "UNIMOD:35"
    assert accs("modification", "35")[0] == "UNIMOD:35"
    assert accs("modification", "carbamidomethyl")[0] == "UNIMOD:4"
    assert "MOD:01060" in accs("modification", "carbamidomethyl")[:5]
    assert accs("modification", "phospho")[0] == "UNIMOD:21"
    assert accs("modification", "MOD:01060")[0] == "MOD:01060"
    assert accs("modification", "no ptm")[0] == "PRIDE:0000398"


def test_rank_pride_lists():
    assert accs("experiment_type", "dia")[0] == "PRIDE:0000450"
    assert accs("experiment_type", "DDA")[0] == "PRIDE:0000627"
    assert accs("experiment_type", "diapasef")[0] == "PRIDE:0000650"
    assert accs("experiment_type", "swath")[0] == "PRIDE:0000447"
    assert accs("experiment_type", "cross-linking")[0] == "PRIDE:0000430"
    assert accs("quantification", "label free")[0] == "PRIDE:0000312"
    assert accs("quantification", "tmt")[0] == "PRIDE:0000314"
    assert accs("quantification", "silac")[0] == "PRIDE:0000315"
    assert "PRIDE:0000436" in accs("quantification", "spectral counting")[:3]


def test_rank_tissue_cell_disease():
    assert accs("tissue", "brain")[0] == "BTO:0000142"
    assert accs("tissue", "BTO:0000142") == ["BTO:0000142"]
    assert accs("tissue", "not applicable")[0] == "PRIDE:0000442"
    assert accs("tissue", "liver")[0] == "BTO:0000759"
    assert accs("cell_type", "B cell")[0] == "CL:0000236"
    assert accs("cell_type", "hepatocyte")[0] == "CL:0000182"
    assert accs("disease", "brain cancer")[0] == "DOID:1319"
    assert accs("disease", "cancer brain")[0] == "DOID:1319"        # word prefixes in any order
    assert accs("disease", "disease free")[0] == "DOID:0000018"
    assert accs("disease", "healthy")[0] == "DOID:0000018"


def test_empty_query_gives_common_terms():
    assert accs("species", "", 3)[0] == "9606"
    assert len(vocab.search("instrument", "", 5)) == 5


def test_unknown_kind_and_aliases():
    with pytest.raises(ValueError):
        vocab.search("planet", "mars")
    assert accs("organism", "human")[0] == "9606"
    assert accs("organism part", "brain")[0] == "BTO:0000142"


def test_results_are_copies():
    t = vocab.search("species", "human", 1)[0]
    t["name"] = "changed"
    t["extra"]["x"] = 1
    again = vocab.search("species", "human", 1)[0]
    assert again["name"] != "changed" and "x" not in again["extra"]


# ---------------------------------------------------------------- speed
@pytest.mark.parametrize("kind,q", [("disease", "e"), ("disease", "car"), ("species", "s"), ("species", "human"),
                                    ("tissue", "b"), ("modification", "o"), ("modification", "35"),
                                    ("cell_type", "cell"), ("instrument", "o"), ("disease", "DOID:1"),
                                    ("disease", "zzzzqq")])
def test_lookups_fast(kind, q):
    vocab.search(kind, q, 20)
    t = time.perf_counter()
    for _ in range(5):
        vocab.search(kind, q, 20)
    assert (time.perf_counter() - t) / 5 < 0.05


def test_mapping_helpers_fast():
    t = time.perf_counter()
    for s in MODELS:
        vocab.instrument_from_model(s[0])
    vocab.modification_from_unimod(4, "C", True)
    assert (time.perf_counter() - t) / (len(MODELS) + 1) < 0.05


# ---------------------------------------------------------------- submission.px formats
def test_px_term_formats():
    assert vocab.px_term(vocab.lookup("species", "9606")) == "[NEWT, 9606, Homo sapiens (Human), ]"
    assert vocab.px_term(vocab.lookup("species", "525919")) == \
        "[NEWT, 525919, Anaerococcus prevotii (strain ATCC 9321 / DSM 20548 / JCM 6508 / NCTC 11806 / PC1), ]"
    assert vocab.px_term(vocab.lookup("instrument", "MS:1003378")) == "[MS, MS:1003378, Orbitrap Astral, ]"
    assert vocab.px_term(vocab.lookup("experiment_type", "PRIDE:0000450")) == \
        "[PRIDE, PRIDE:0000450, Data-independent acquisition, ]"
    assert vocab.px_term(vocab.lookup("modification", "MOD:01060")) == \
        "[MOD, MOD:01060, S-carboxamidomethyl-L-cysteine, ]"
    assert vocab.px_term(vocab.lookup("modification", "UNIMOD:4")) == "[UNIMOD, UNIMOD:4, Carbamidomethyl, ]"
    assert vocab.px_term(vocab.lookup("modification", "PRIDE:0000398")) == \
        "[PRIDE, PRIDE:0000398, No PTMs are included in the dataset, ]"
    assert vocab.px_term(vocab.lookup("tissue", "BTO:0000142")) == "[BTO, BTO:0000142, brain, ]"
    assert vocab.px_term(vocab.lookup("tissue", "PRIDE:0000442")) == \
        "[PRIDE, PRIDE:0000442, Tissue not applicable to dataset, ]"
    assert vocab.px_term(vocab.lookup("cell_type", "CL:0000236")) == "[CL, CL:0000236, B cell, ]"
    assert vocab.px_term(vocab.lookup("disease", "DOID:1319")) == "[DOID, DOID:1319, brain cancer, ]"
    assert vocab.px_term(vocab.lookup("disease", "DOID:0000018")) == "[DOID, DOID:0000018, disease free, ]"
    assert vocab.px_term(vocab.lookup("quantification", "PRIDE:0000314")) == "[PRIDE, PRIDE:0000314, TMT, ]"


def test_px_term_edge_cases():
    custom = dict(vocab.lookup("instrument", "MS:1000031"), value="Prototype X")
    assert vocab.px_term(custom) == "[MS, MS:1000031, instrument model, Prototype X]"
    ols_like = {"cv": "NCBITAXON", "accession": "NCBITaxon:33034", "name": "Anaerococcus prevotii"}
    assert vocab.px_term(ols_like) == "[NEWT, 33034, Anaerococcus prevotii, ]"
    # commas would split the quadruplet in the PX parser, tabs would break the file
    assert vocab.px_term({"cv": "DOID", "accession": "DOID:101112", "name": "Trypanosomiasis, African"}) == \
        "[DOID, DOID:101112, Trypanosomiasis African, ]"
    assert vocab.px_term({"cv": "", "accession": "", "name": "Patient", "value": "a\tb"}) == "[, , Patient, a b]"
    na = vocab.search("cell_type", "not applicable", 1)[0]
    assert na["extra"]["not_applicable"] and vocab.px_term(na) == ""
    assert vocab.px_term(None) == ""


# ---------------------------------------------------------------- SDRF formats
def test_sdrf_values():
    sv = vocab.sdrf_value
    assert sv("species", vocab.lookup("species", "9606")) == "homo sapiens"
    assert sv("organism", vocab.lookup("species", "525919")) == "anaerococcus prevotii dsm 20548"
    assert sv("instrument", vocab.lookup("instrument", "MS:1003378")) == "NT=Orbitrap Astral;AC=MS:1003378"
    assert sv("experiment_type", vocab.lookup("experiment_type", "PRIDE:0000450")) == \
        "NT=Data-independent acquisition;AC=PRIDE:0000450"
    assert sv("tissue", vocab.lookup("tissue", "BTO:0000759")) == "liver"
    assert sv("tissue", vocab.lookup("tissue", "PRIDE:0000442")) == "not applicable"
    assert sv("disease", vocab.lookup("disease", "DOID:0000018")) == "normal"
    assert sv("disease", vocab.lookup("disease", "DOID:1612")) == "breast cancer"
    assert sv("cell_type", vocab.search("cell_type", "not applicable", 1)[0]) == "not applicable"
    assert sv("modification", vocab.lookup("modification", "PRIDE:0000398")) == "not applicable"
    assert sv("modification", vocab.lookup("modification", "UNIMOD:35")) == "NT=Oxidation;AC=UNIMOD:35"


def test_sdrf_modification_from_unimod():
    m = vocab.modification_from_unimod(4, "C", True)
    assert vocab.sdrf_value("modification", m) == "NT=Carbamidomethyl;AC=UNIMOD:4;TA=C;MT=fixed;PP=Anywhere"
    m = vocab.modification_from_unimod("UniMod:35", "M", False)
    assert vocab.sdrf_value("modification", m) == "NT=Oxidation;AC=UNIMOD:35;TA=M;MT=variable;PP=Anywhere"
    m = vocab.modification_from_unimod(1, "Protein N-term", False)
    assert vocab.sdrf_value("modification", m) == "NT=Acetyl;AC=UNIMOD:1;MT=variable;PP=Protein N-term"


# ---------------------------------------------------------------- modification mapping (PSI-MOD xrefs)
@pytest.mark.parametrize("uid,site,expect", [
    (4, "C", "MOD:01060"),          # S-carboxamidomethyl-L-cysteine
    (4, None, "MOD:00397"),         # iodoacetamide derivatized residue
    ("UniMod:35", "M", "MOD:00719"),  # L-methionine sulfoxide
    (35, None, "MOD:00425"),        # monohydroxylated residue
    (1, "N-term", "MOD:01458"),     # alpha-amino acetylated residue
    (1, "Protein N-term", "MOD:01458"),
    (1, "K", "MOD:00064"),          # N6-acetyl-L-lysine
    (1, None, "MOD:00394"),         # (mono)acetylated residue
    (21, None, "MOD:00696"),        # phosphorylated residue
    (21, "STY", "MOD:00696"),
    (21, ["S", "T", "Y"], "MOD:00696"),
    (21, "S", "MOD:00046"), (21, "T", "MOD:00047"), (21, "Y", "MOD:00048"),
    (7, "N", "MOD:00684"), (7, "Q", "MOD:00685"),
    (28, "Q", "MOD:00040"),         # Gln->pyro-Glu (only at N-term)
    (121, None, "MOD:00492"),       # GG: only one PSI-MOD equivalent (K)
    (737, "K", "MOD:01722"),
])
def test_modification_from_unimod_psimod(uid, site, expect):
    t = vocab.modification_from_unimod(uid, site, False)
    assert t["cv"] == "MOD" and t["accession"] == expect
    assert t["extra"]["unimod_accession"] == f"UNIMOD:{vocab._unimod_number(uid)}"


def test_modification_from_unimod_without_psimod_and_unknown():
    t = vocab.modification_from_unimod(2016, "K", True)        # TMTpro: no PSI-MOD term
    assert (t["cv"], t["accession"], t["name"]) == ("UNIMOD", "UNIMOD:2016", "TMTpro")
    assert vocab.px_term(t) == "[UNIMOD, UNIMOD:2016, TMTpro, ]"
    assert vocab.modification_from_unimod(999999) is None
    assert vocab.modification_from_unimod("nonsense") is None
    t = vocab.modification_from_unimod(4, "C", True)
    assert t["extra"]["fixed"] is True and abs(t["extra"]["mono_mass"] - 57.021464) < 1e-6


# ---------------------------------------------------------------- instrument model strings
MODELS = [
    ("Orbitrap Astral", "MS:1003378"), ("Thermo Scientific Orbitrap Astral", "MS:1003378"),
    ("Orbitrap Astral Zoom", "MS:1003442"), ("Q Exactive HF-X", "MS:1002877"),
    ("Q Exactive HF-X Orbitrap", "MS:1002877"), ("Q Exactive HF Orbitrap", "MS:1002523"),
    ("Q Exactive Orbitrap", "MS:1001911"), ("Q Exactive Plus Orbitrap", "MS:1002634"), ("Exactive Plus", "MS:1002526"),
    ("Exploris 480", "MS:1003028"), ("Orbitrap Exploris 480", "MS:1003028"), ("Orbitrap Exploris 240", "MS:1003094"),
    ("Orbitrap Fusion Lumos", "MS:1002732"), ("Fusion Lumos", "MS:1002732"), ("Orbitrap Fusion", "MS:1002416"),
    ("Orbitrap Eclipse", "MS:1003029"), ("Orbitrap Ascend", "MS:1003356"), ("LTQ Orbitrap Elite", "MS:1001910"),
    ("LTQ Orbitrap Velos", "MS:1001742"), ("Orbitrap Velos Pro", "MS:1003096"), ("LTQ Orbitrap XL", "MS:1000556"),
    ("TSQ Altis", "MS:1002874"), ("timsTOF Pro 2", "MS:1003230"), ("timsTOF Pro", "MS:1003005"),
    ("timsTOF SCP", "MS:1003231"), ("timsTOF HT", "MS:1003404"), ("timsTOF Ultra", "MS:1003383"),
    ("TripleTOF 6600", "MS:1002533"), ("ZenoTOF 7600", "MS:1003293"), ("Synapt G2-Si", "MS:1002726"),
    ("Thermo Fisher Scientific Orbitrap Exploris 480 mass spectrometer", "MS:1003028"),
    ("Q Exactive UHMR", "MS:1003245"), ("MS:1003378", "MS:1003378"),
]


@pytest.mark.parametrize("model,acc", MODELS)
def test_instrument_from_model(model, acc):
    t = vocab.instrument_from_model(model)
    assert t is not None and t["accession"] == acc


@pytest.mark.parametrize("model", ["", None, "unknown thing", "Orbitrap", "mass spectrometer"])
def test_instrument_from_model_none(model):
    assert vocab.instrument_from_model(model) is None


# ---------------------------------------------------------------- proposals
def test_experiment_type_for():
    one = lambda a, **k: [t["accession"] for t in vocab.experiment_type_for(a, **k)]  # noqa: E731
    assert one("DIA") == ["PRIDE:0000450"]
    assert one("DDA") == ["PRIDE:0000627"]
    assert one("diaPASEF") == ["PRIDE:0000650"]
    assert one("SWATH") == ["PRIDE:0000447"]
    assert one("PRM") == ["PRIDE:0000629"]
    assert one("SRM") == ["PRIDE:0000630"]
    assert one("top-down") == ["PRIDE:0000427"]
    assert one("") == [] and one(None) == []
    assert one("DDA", labels=["cross-linking"]) == ["PRIDE:0000627", "PRIDE:0000430"]


def test_quantification_for():
    q = lambda e, l=None: [t["accession"] for t in vocab.quantification_for(e, l)]  # noqa: E731
    assert q("DIA-NN") == ["PRIDE:0000312"]                 # label free
    assert q("DIA-NN", ["mTRAQ"]) == ["PRIDE:0000846"]
    assert q("MaxQuant", []) == ["PRIDE:0000425"]           # MS1 intensity based label-free
    assert q("MaxQuant", ["TMT10plex"]) == ["PRIDE:0000314"]
    assert q("FragPipe", "iTRAQ4plex") == ["PRIDE:0000530"]
    assert q("MaxQuant", "SILAC") == ["PRIDE:0000315"]
    assert q("Scaffold") == ["PRIDE:0000436"]
    assert q(None, None) == []


# ---------------------------------------------------------------- online / offline
def _block_network(monkeypatch):
    def refuse(*a, **k):
        raise OSError("network blocked by test")
    monkeypatch.setattr(socket.socket, "connect", refuse)
    monkeypatch.setattr(socket, "create_connection", refuse)
    monkeypatch.setattr(urllib.request, "urlopen", refuse)


def test_offline_with_network_blocked(monkeypatch):
    _block_network(monkeypatch)
    vocab._OLS_CACHE.clear()
    for kind, q in [("species", "anaerococcus"), ("species", "some organism nobody has"), ("instrument", "astral"),
                    ("modification", "oxidation"), ("tissue", "liver"), ("disease", "zzzz")]:
        t = time.perf_counter()
        a = vocab.search(kind, q, 20, online=True)
        assert time.perf_counter() - t < 1.0
        assert a == vocab.search(kind, q, 20)


def test_online_tops_up_with_ols(monkeypatch):
    calls = []

    def fake_fetch(url, timeout):
        calls.append(url)
        assert timeout <= 4.0
        return {"response": {"docs": [
            {"obo_id": "NCBITaxon:879305", "label": "Anaerococcus prevotii ACS-065-V-Col13", "ontology_name": "ncbitaxon"},
            {"obo_id": "NCBITaxon:525919", "label": "Anaerococcus prevotii DSM 20548", "ontology_name": "ncbitaxon"},
        ]}}
    monkeypatch.setattr(vocab, "_ols_fetch", fake_fetch)
    vocab._OLS_CACHE.clear()
    res = vocab.search("species", "anaerococcus prevotii", 20, online=True)
    assert "ontology=ncbitaxon" in calls[0]
    got = [t["accession"] for t in res]
    assert got[:2] == ["33034", "525919"] and got.count("525919") == 1     # offline first, no duplicates
    ols = [t for t in res if t["extra"].get("source") == "ols"]
    assert ols and ols[0]["cv"] == "NEWT" and ols[0]["accession"] == "879305"
    assert vocab.px_term(ols[0]) == "[NEWT, 879305, Anaerococcus prevotii ACS-065-V-Col13, ]"
    assert vocab.sdrf_value("species", ols[0]) == "anaerococcus prevotii acs-065-v-col13"


def test_online_instrument_and_mod_labels(monkeypatch):
    monkeypatch.setattr(vocab, "_ols_fetch", lambda url, timeout: {"response": {"docs": [
        {"obo_id": "UNIMOD:99998", "label": "Madeup", "ontology_name": "unimod"},
        {"obo_id": "MOD:99999", "label": "made-up residue", "ontology_name": "mod"}]}})
    vocab._OLS_CACHE.clear()
    res = vocab.search("modification", "zzqqmadeup", 5, online=True)
    assert [(t["cv"], t["accession"]) for t in res] == [("UNIMOD", "UNIMOD:99998"), ("MOD", "MOD:99999")]


def test_online_slow_server_is_cut_off(monkeypatch):
    def slow(url, timeout):
        time.sleep(10)
        return {}
    monkeypatch.setattr(vocab, "_ols_fetch", slow)
    monkeypatch.setattr(vocab, "OLS_TIMEOUT", 0.3)
    vocab._OLS_CACHE.clear()
    t = time.perf_counter()
    assert vocab.search("species", "zzqq nothing", 5, online=True) == []
    assert time.perf_counter() - t < 2


def test_online_garbage_response(monkeypatch):
    monkeypatch.setattr(vocab, "_ols_fetch", lambda url, timeout: ["not", "a", "dict"])
    vocab._OLS_CACHE.clear()
    assert vocab.search("tissue", "zzqq", 5, online=True) == []
