"""Controlled vocabularies for submission.px and the SDRF sample sheet.

Offline first: the lists in server/data/vocab/*.json (made by tests/build_vocab.py from PSI-MS, Unimod, PSI-MOD, the
PRIDE CV, BTO, CL, DOID, UniProt/NCBI taxonomy and the PX Submission Tool's own drop-down lists) answer every search.
With ``online=True`` EBI OLS4 tops up a short result list; any network problem just means the offline answer.

A term is a dict ``{"cv", "accession", "name", "label", "synonyms", "extra"}``:
  cv/accession/name  exactly what goes into submission.px (``[cv, accession, name, value]``)
  label              what to show in the UI (the PX tool's own wording where it has one)
  extra              kind-specific facts (vendor, sites, PSI-MOD mapping, NCBI name, px_tool flag, notes ...)

Formats confirmed against the PX Submission Tool 2.11.7 (core library CvParam.toString / SubmissionFileParser,
SubmissionValidator) and the PX summary file format spec 2.2.1:
  [NEWT, 9606, Homo sapiens (Human), ]          species: NEWT label, bare NCBI taxonomy number
  [MS, MS:1003378, Orbitrap Astral, ]           instrument: MS (or PRIDE for affinity platforms)
  [MOD, MOD:01060, S-carboxamidomethyl-L-cysteine, ]   modification: MOD preferred, UNIMOD accepted
  [PRIDE, PRIDE:0000450, Data-independent acquisition, ]   experiment type / quantification: PRIDE (or MS)
  [BTO, BTO:0000142, brain, ]  [CL, CL:0000236, B cell, ]  [DOID, DOID:1319, brain cancer, ]
"""
from __future__ import annotations

import heapq
import json
import re
import threading
import urllib.parse
import urllib.request
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data" / "vocab"
KINDS = ("species", "tissue", "cell_type", "disease", "instrument", "modification", "experiment_type", "quantification")
_ALIASES = {
    "organism": "species", "taxonomy": "species", "newt": "species", "ncbitaxon": "species",
    "organism part": "tissue", "organism_part": "tissue", "bto": "tissue",
    "cell type": "cell_type", "celltype": "cell_type", "cl": "cell_type",
    "doid": "disease", "instrument model": "instrument", "instrument_model": "instrument", "ms": "instrument",
    "mod": "modification", "modifications": "modification", "ptm": "modification", "unimod": "modification",
    "modification parameters": "modification",
    "experiment": "experiment_type", "experiment type": "experiment_type", "msmethod": "experiment_type",
    "acquisition": "experiment_type", "proteomics data acquisition method": "experiment_type",
    "quantification method": "quantification", "quantification_method": "quantification", "quant": "quantification",
}

OLS_URL = "https://www.ebi.ac.uk/ols4/api/search"
OLS_TIMEOUT = 4.0
# the ontologies the PX Submission Tool itself searches in OLS for "other ..." (AbstractMetadataComboSelectionModel)
OLS_ONTOLOGY = {"species": "ncbitaxon", "tissue": "bto", "cell_type": "cl", "disease": "doid", "instrument": "ms",
                "modification": "unimod,mod", "experiment_type": "pride", "quantification": "pride"}
OLS_CHILDREN_OF = {"instrument": "http://purl.obolibrary.org/obo/MS_1000031"}
_UA = {"User-Agent": "PRIDE-Packager (local app)", "Accept": "application/json"}

_WORD = re.compile(r"[a-z0-9]+")
_NONALNUM = re.compile(r"[^a-z0-9]+")


def _kind(kind: str) -> str:
    k = (kind or "").strip().lower()
    k = _ALIASES.get(k, k)
    if k not in KINDS:
        raise ValueError(f"Unknown vocabulary kind: {kind!r} (expected one of {', '.join(KINDS)})")
    return k


def _norm(s) -> str:
    return " ".join(str(s or "").lower().split())


def _squash(s) -> str:
    return _NONALNUM.sub("", str(s or "").lower())


def _copy(t: dict) -> dict:
    return {**t, "synonyms": list(t.get("synonyms") or []), "extra": dict(t.get("extra") or {})}


# ---------------------------------------------------------------- index
class _Index:
    __slots__ = ("kind", "terms", "rows", "by_acc", "meta", "order")

    def __init__(self, kind: str, obj: dict):
        self.kind = kind
        self.terms: list[dict] = obj["terms"]
        self.meta = {k: v for k, v in obj.items() if k != "terms"}
        self.rows = []
        self.by_acc: dict[str, int] = {}
        for i, t in enumerate(self.terms):
            name, label = _norm(t["name"]), _norm(t.get("label") or t["name"])
            syns = tuple(dict.fromkeys(_norm(s) for s in (t.get("synonyms") or []) if s))
            fields = (name,) + ((label,) if label != name else ()) + syns
            sq = tuple(_squash(f) for f in fields)
            words = frozenset(w for f in fields for w in _WORD.findall(f))
            self.rows.append((name, label, syns, "\n".join(fields), sq, "\n".join(sq), words,
                              _priority(kind, t), len(t["name"])))
            acc = (t.get("accession") or "").upper()
            if acc and acc not in self.by_acc:
                self.by_acc[acc] = i
        self.order = sorted(range(len(self.terms)), key=lambda i: (-self.rows[i][7], self.rows[i][8]))

    def get(self, accession: str):
        i = self.by_acc.get((accession or "").strip().upper())
        return None if i is None else self.terms[i]


def _priority(kind: str, t: dict) -> float:
    ex = t.get("extra") or {}
    p = 0.0
    if ex.get("px_tool"):
        p += 300_000
    p += min(float(ex.get("pride_projects") or 0), 100_000)
    p += min(float(ex.get("swissprot") or 0), 25_000) / 10
    if ex.get("obsolete"):
        p -= 1_000_000
    if kind == "instrument" and ex.get("category"):
        p -= 200_000
    if kind == "modification":
        cv = t.get("cv")
        if cv == "UNIMOD":
            num = int(t["accession"].split(":")[1])
            p += 500_000 + (2_000 if any(not s.get("hidden") for s in ex.get("sites", [])) else 0) + max(0, 2_000 - num)
        elif cv == "MOD":
            p += 100_000 if ex.get("mapped") == "*" else 50_000 if ex.get("mapped") else 0
        elif ex.get("no_ptm"):
            p += 400_000
    if kind == "species" and ex.get("rank") in ("species", "strain"):
        p += 10
    return p


_INDEX: dict[str, _Index] = {}
_LOCK = threading.Lock()


def _index(kind: str) -> _Index:
    k = _kind(kind)
    idx = _INDEX.get(k)
    if idx is None:
        with _LOCK:
            idx = _INDEX.get(k)
            if idx is None:
                obj = json.loads((DATA / f"{k}.json").read_text(encoding="utf-8"))
                if k == "modification":
                    _mark_mapped_mods(obj["terms"])
                idx = _INDEX[k] = _Index(k, obj)
    return idx


def _mark_mapped_mods(terms: list[dict]) -> None:
    """Tag PSI-MOD terms that are the PSI-MOD equivalent of a Unimod term at a commonly reported site."""
    mods = {t["accession"]: t for t in terms if t["cv"] == "MOD"}
    for t in terms:
        if t["cv"] != "UNIMOD":
            continue
        common = {s["site"] for s in t["extra"].get("sites", []) if not s.get("hidden")}
        for key, m in (t["extra"].get("psimod") or {}).items():
            mt = mods.get(m["accession"])
            if mt is None:
                continue
            if key == "*":
                mt["extra"]["mapped"] = "*"
            elif key.split("@")[0] in common and mt["extra"].get("mapped") != "*":
                mt["extra"]["mapped"] = key


def preload(kinds=KINDS) -> None:
    """Load (and index) the lists now, e.g. in a background thread at app start, so the first search is fast."""
    for k in kinds:
        _index(k)


def info() -> dict:
    """Versions and counts of the bundled lists (for an About box / README)."""
    p = DATA / "sources.json"
    return json.loads(p.read_text()) if p.exists() else {}


def lookup(kind: str, accession: str) -> dict | None:
    """The bundled term with this accession (e.g. lookup("species", "9606")), or None."""
    k = _kind(kind)
    acc = (accession or "").strip()
    if k == "species":
        acc = re.sub(r"^(ncbitaxon|newt|taxid|txid)[:_ ]?", "", acc, flags=re.I)
    elif k == "modification":
        acc = re.sub(r"^unimod[:_ ]?", "UNIMOD:", acc, flags=re.I)
    t = _index(k).get(acc)
    return _copy(t) if t else None


# ---------------------------------------------------------------- search
def _accession_candidates(kind: str, q: str) -> set[str]:
    s = q.strip().upper().replace(" ", "")
    out = {s}
    if kind == "species":
        s2 = re.sub(r"^(NCBITAXON|NEWT|TAXID|TXID)[:_]?", "", s)
        out.add(s2)
    elif kind == "modification":
        if s.isdigit():
            out.add(f"UNIMOD:{int(s)}")
        out.add(re.sub(r"^UNIMOD[:_]?", "UNIMOD:", s))
        if re.fullmatch(r"MOD[:_]?\d+", s):
            out.add("MOD:" + s[3:].lstrip(":_").zfill(5))
    elif kind in ("tissue", "cell_type", "disease", "instrument"):
        prefix = {"tissue": "BTO", "cell_type": "CL", "disease": "DOID", "instrument": "MS"}[kind]
        digits = re.sub(rf"^{prefix}[:_]?", "", s)
        if digits.isdigit():
            out.add(f"{prefix}:{digits.zfill(7) if kind != 'disease' else digits}")
    elif kind in ("experiment_type", "quantification"):
        digits = re.sub(r"^PRIDE[:_]?", "", s)
        if digits.isdigit():
            out.add(f"PRIDE:{digits.zfill(7)}")
    return out


def _offline(kind: str, query: str, limit: int) -> list[dict]:
    idx = _index(kind)
    q = _norm(query)
    if not q:
        return [_copy(idx.terms[i]) for i in idx.order[:limit]]
    qs = _squash(q)
    qwords = _WORD.findall(q) or [q]
    acc_hits = {idx.by_acc[a] for a in _accession_candidates(kind, query) if a in idx.by_acc}
    acc_q = q.upper().replace(" ", "")
    acc_partial = len(acc_q) >= 4 and any(c.isdigit() for c in acc_q)
    scored = []
    for i, (name, label, syns, blob, sq, sqblob, words, prio, ln) in enumerate(idx.rows):
        if i in acc_hits:
            scored.append((-1, -prio, ln, i))
            continue
        if not all(w in blob for w in qwords) and not (qs and qs in sqblob):
            if acc_partial and acc_q in (idx.terms[i].get("accession") or "").upper():
                scored.append((7, -prio, ln, i))
            continue
        if q == name or q == label or q in syns:
            tier = 0
        elif qs and qs in sq:
            tier = 1
        elif name.startswith(q) or label.startswith(q):
            tier = 2
        elif any(s.startswith(q) for s in syns):
            tier = 3
        elif all(any(w.startswith(qw) for w in words) for qw in qwords):
            tier = 4
        elif q in blob:
            tier = 5
        elif qs and qs in sqblob:
            tier = 6
        else:
            continue
        scored.append((tier, -prio, ln, i))
    return [_copy(idx.terms[i]) for *_, i in heapq.nsmallest(limit, scored)]


def search(kind: str, query: str, limit: int = 20, online: bool = False) -> list[dict]:
    """Ranked terms for a search box: exact name/synonym, then prefix, word prefix, substring; accessions match too
    ("9606", "NCBITaxon:9606", "MS:1003378", "UNIMOD:35", "UniMod:35", "35" for Unimod, "BTO:0000142").

    An empty query returns the most used terms. ``online=True`` adds EBI OLS4 hits (marked extra.source = "ols") when
    the bundled list has fewer than ``limit``; without internet the offline result comes back unchanged.
    """
    k = _kind(kind)
    limit = max(1, int(limit or 20))
    res = _offline(k, query or "", limit)
    if online and len(res) < limit and (query or "").strip():
        have = {(t["cv"], t["accession"]) for t in res}
        for t in _ols_search(k, query.strip(), limit):
            if (t["cv"], t["accession"]) in have or _index(k).get(t["accession"]):
                continue
            have.add((t["cv"], t["accession"]))
            res.append(t)
            if len(res) >= limit:
                break
    return res


# ---------------------------------------------------------------- OLS (online bonus)
_OLS_CACHE: dict[tuple, list] = {}


def _ols_fetch(url: str, timeout: float) -> dict:
    with urllib.request.urlopen(urllib.request.Request(url, headers=_UA), timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))


def _ols_search(kind: str, query: str, limit: int) -> list[dict]:
    key = (kind, query.lower(), limit)
    if key in _OLS_CACHE:
        return [_copy(t) for t in _OLS_CACHE[key]]
    params = {"q": query, "ontology": OLS_ONTOLOGY[kind], "rows": max(limit, 10),
              "fieldList": "obo_id,label,ontology_name,synonym,exact_synonyms,related_synonyms,description"}
    if kind in OLS_CHILDREN_OF:
        params["allChildrenOf"] = OLS_CHILDREN_OF[kind]
    url = OLS_URL + "?" + urllib.parse.urlencode(params)
    box: dict = {}

    def work():
        try:
            box["data"] = _ols_fetch(url, OLS_TIMEOUT)
        except Exception as e:  # noqa: BLE001  (any network / JSON problem = no online results)
            box["error"] = e

    th = threading.Thread(target=work, daemon=True, name="ols-search")
    th.start()
    th.join(OLS_TIMEOUT + 0.5)              # hard cap: never hold the UI longer than ~4 s
    data = box.get("data")
    if not isinstance(data, dict):
        return []
    out = []
    try:
        docs = data.get("response", {}).get("docs", [])
    except AttributeError:
        return []
    for d in docs:
        t = _from_ols(kind, d)
        if t:
            out.append(t)
    if len(_OLS_CACHE) > 256:
        _OLS_CACHE.clear()
    _OLS_CACHE[key] = out
    return [_copy(t) for t in out]


def _from_ols(kind: str, d: dict) -> dict | None:
    obo, label, onto = d.get("obo_id"), d.get("label"), (d.get("ontology_name") or "").lower()
    if not obo or not label or ":" not in obo:
        return None
    syn = []
    for k in ("synonym", "exact_synonyms", "related_synonyms"):
        v = d.get(k) or []
        syn += [v] if isinstance(v, str) else list(v)
    syn = list(dict.fromkeys(s for s in syn if s and s != label))[:10]
    extra = {"source": "ols", "ontology": onto}
    desc = d.get("description")
    if desc:
        extra["description"] = desc[0] if isinstance(desc, list) else str(desc)
    if onto == "ncbitaxon" or kind == "species":
        # what the PX Submission Tool does with an OLS NCBITaxon hit: NEWT label, number after the colon
        extra["ncbi_name"] = label
        return {"cv": "NEWT", "accession": obo.split(":", 1)[1], "name": label, "label": label, "synonyms": syn,
                "extra": extra}
    cv = obo.split(":", 1)[0].upper() if onto in ("mod", "unimod") else onto.upper()
    if kind == "modification" and cv == "UNIMOD":
        obo = "UNIMOD:" + obo.split(":", 1)[1]
    return {"cv": cv, "accession": obo, "name": label, "label": label, "synonyms": syn, "extra": extra}


# ---------------------------------------------------------------- output formats
def _px_clean(s) -> str:
    """Make a value safe inside [a, b, c, d]: the PX parser splits on commas and the file is tab separated."""
    s = str(s if s is not None else "")
    s = s.replace("\t", " ").replace("\r", " ").replace("\n", " ").replace(",", " ")
    s = s.replace("[", "(").replace("]", ")")
    return " ".join(s.split())


def px_term(term: dict | None) -> str:
    """The term as submission.px writes it: ``[CV, accession, name, value]`` (PX tool CvParam.toString layout,
    e.g. ``[NEWT, 9606, Homo sapiens (Human), ]``). Returns "" for the 'not applicable' placeholders that must simply
    be left out (cell type, disease). A ``value`` key (or extra.value) fills the 4th field, e.g. the real model name
    with the generic [MS, MS:1000031, instrument model, <name>]."""
    if not term:
        return ""
    ex = term.get("extra") or {}
    if ex.get("px_omit"):
        return ""
    cv = (term.get("cv") or "").strip()
    acc = (term.get("accession") or "").strip()
    if cv.upper() in ("NEWT", "NCBITAXON") or acc.upper().startswith("NCBITAXON:"):
        cv, acc = "NEWT", acc.split(":")[-1]
    value = term.get("value")
    if value is None:
        value = ex.get("value", "")
    return f"[{_px_clean(cv)}, {_px_clean(acc)}, {_px_clean(term.get('name', ''))}, {_px_clean(value)}]"


_TERMINI = {"n-term": ("N-term", "Any N-term"), "nterm": ("N-term", "Any N-term"),
            "any n-term": ("N-term", "Any N-term"), "peptide n-term": ("N-term", "Any N-term"),
            "protein n-term": ("N-term", "Protein N-term"), "c-term": ("C-term", "Any C-term"),
            "cterm": ("C-term", "Any C-term"), "any c-term": ("C-term", "Any C-term"),
            "peptide c-term": ("C-term", "Any C-term"), "protein c-term": ("C-term", "Protein C-term")}


def sdrf_value(kind: str, term: dict | None) -> str:
    """The term as an SDRF-Proteomics cell (spec v1.1.0, bigbio/proteomics-sample-metadata):
    organism -> NCBI scientific name in lower case ("homo sapiens"); organism part / cell type / disease -> the
    ontology name ("liver"; PRIDE "not applicable" terms -> "not applicable"; disease free -> "normal");
    instrument / acquisition / quantification -> "NT=<name>;AC=<accession>";
    modification -> "NT=Carbamidomethyl;AC=UNIMOD:4;TA=C;MT=fixed;PP=Anywhere" (TA/MT/PP only when known)."""
    k = _kind(kind)
    if not term:
        return ""
    ex = term.get("extra") or {}
    name, acc = term.get("name") or "", term.get("accession") or ""
    if ex.get("not_applicable"):
        return "not applicable"
    if k == "species":
        n = ex.get("ncbi_name") or re.sub(r"\s*\([^()]*\)\s*$", "", name)
        return n.lower()
    if k in ("tissue", "cell_type"):
        return name
    if k == "disease":
        return "normal" if ex.get("disease_free") or acc in ("PRIDE:0000018", "DOID:0000018") else name
    if k == "modification":
        if ex.get("no_ptm"):
            return "not applicable"
        um_acc, um_name = ex.get("unimod_accession"), ex.get("unimod_name")
        if not um_acc and term.get("cv") == "UNIMOD":
            um_acc, um_name = acc, name
        if not um_acc and isinstance(ex.get("unimod"), list) and len(ex["unimod"]) == 1:
            u = lookup("modification", ex["unimod"][0])
            if u:
                um_acc, um_name = u["accession"], u["name"]
        parts = [f"NT={um_name}", f"AC={um_acc}"] if um_acc else [f"NT={name}", f"AC={acc}"]
        site = ex.get("site")
        if not site and term.get("cv") == "MOD" and re.fullmatch(r"[A-Z]", ex.get("origin") or "") \
                and ex.get("origin") != "X":
            site = ex["origin"]
        if site:
            parts.append(f"TA={site}")
        if ex.get("fixed") is not None:
            parts.append("MT=fixed" if ex["fixed"] else "MT=variable")
        if ex.get("position"):
            parts.append(f"PP={ex['position']}")
        return ";".join(parts)
    if ex.get("custom") and term.get("value"):
        return f"NT={term['value']};AC={acc}"
    return f"NT={name};AC={acc}"


# ---------------------------------------------------------------- instruments from raw / mzML model strings
_VENDOR = re.compile(r"^(thermo\s*fisher\s*scientific|thermo\s*scientific|thermo\s*electron|thermo\s*finnigan|"
                     r"thermofisher|thermo|finnigan|bruker\s*daltonics|bruker\s*daltonik|bruker|ab\s*sciex|sciex|"
                     r"applied\s*biosystems|waters|agilent\s*technologies|agilent|shimadzu)\b[\s:,-]*", re.I)
_TAIL = re.compile(r"\s*(mass\s*spectrometer|instrument|\(.*?\))\s*$", re.I)
_MODEL_KEYS: dict[str, int] | None = None


def _model_key(s: str) -> str:
    s = (s or "").strip().replace("+", " plus")
    for _ in range(3):
        s2 = _TAIL.sub("", _VENDOR.sub("", s)).strip()
        if s2 == s:
            break
        s = s2
    return _squash(s)


def _model_keys() -> dict[str, int]:
    global _MODEL_KEYS
    if _MODEL_KEYS is None:
        idx = _index("instrument")
        keys: dict[str, int] = {}
        for i, t in enumerate(idx.terms):
            if t["cv"] != "MS" or t["extra"].get("category"):
                continue
            for s in [t["name"]] + list(t.get("synonyms") or []):
                k = _model_key(s)
                if len(k) >= 2:
                    keys.setdefault(k, i)
        _MODEL_KEYS = keys
    return _MODEL_KEYS


def instrument_from_model(model_string: str) -> dict | None:
    """Map an instrument model string from ThermoRawFileParser / mzML / Bruker metadata ("Orbitrap Astral",
    "Q Exactive HF-X Orbitrap", "Thermo Scientific Exploris 480", "timsTOF Pro 2", "MS:1003378") to the PSI-MS term.
    None when nothing matches safely (the user then picks it)."""
    if not model_string or not str(model_string).strip():
        return None
    s = str(model_string).strip()
    idx = _index("instrument")
    m = re.search(r"\bMS[:_]\d{7}\b", s, re.I)
    if m:
        t = idx.get(m.group(0).upper().replace("_", ":"))
        if t:
            return _copy(t)
    keys = _model_keys()
    k = _model_key(s)
    if not k:
        return None
    variants = [k]
    if k.endswith("orbitrap") and len(k) > 8:
        variants.append(k[:-8])
    if not k.startswith("orbitrap"):
        variants.append("orbitrap" + k)
    if k.startswith("ltq") and "orbitrap" in k:
        variants.append(k[3:])
    variants.append(k.replace("massspectrometer", ""))
    for v in variants:
        if v in keys:
            return _copy(idx.terms[keys[v]])
    # longest known model name inside the string ("qexactivehfxorbitrapms" -> "qexactivehfx")
    inside = [key for key in keys if len(key) >= 5 and key in k]
    if inside:
        best = max(inside, key=lambda key: (len(key), _priority("instrument", idx.terms[keys[key]])))
        return _copy(idx.terms[keys[best]])
    # the string is the model name without its family word ("fusionlumos" -> "orbitrapfusionlumos")
    if len(k) >= 5 and k not in ("orbitrap", "exactive"):
        for pre in ("orbitrap", "q", "ltqorbitrap"):
            if pre + k in keys:
                return _copy(idx.terms[keys[pre + k]])
    return None


# ---------------------------------------------------------------- modifications from search-engine output
def _unimod_number(unimod_id) -> int | None:
    m = re.search(r"(\d+)", str(unimod_id or ""))
    return int(m.group(1)) if m else None


def modification_from_unimod(unimod_id, site=None, fixed: bool | None = None) -> dict | None:
    """The submission.px term for a Unimod modification as reported by DIA-NN "(UniMod:4)", MaxQuant, FragPipe...

    PSI-MOD is the PX format's preferred option, so the PSI-MOD equivalent is returned when PSI-MOD maps one (its
    Unimod xrefs, site-specific when ``site`` is one residue: UniMod:4 + C -> MOD:01060 S-carboxamidomethyl-L-cysteine;
    no site / several residues -> the general term, e.g. UniMod:21 -> MOD:00696 phosphorylated residue); otherwise
    the Unimod term itself. ``site``: residue letter(s) ("C", "STY", ["S","T"]), or "N-term", "Protein N-term",
    "C-term"... ``fixed``: True/False/None (unknown). extra carries unimod_accession, unimod_name, site, position,
    fixed and mono_mass, which sdrf_value uses. None for an unknown Unimod id."""
    n = _unimod_number(unimod_id)
    if n is None:
        return None
    idx = _index("modification")
    u = idx.get(f"UNIMOD:{n}")
    if u is None:
        return None
    ex_u = u["extra"]
    residues, terminus, position = [], None, None
    sites_in = site if isinstance(site, (list, tuple, set)) else ([site] if site else [])
    for s in sites_in:
        s = str(s).strip()
        if not s:
            continue
        # lower-case "n" / "c" = terminus (MSFragger style); upper-case N / C = asparagine / cysteine
        tkey = {"n": ("N-term", "Any N-term"), "c": ("C-term", "Any C-term")}.get(s) or _TERMINI.get(s.lower())
        if tkey:
            terminus, position = tkey
        elif re.fullmatch(r"[A-Za-z]+", s):
            residues += [c.upper() for c in s]
        else:
            m = re.fullmatch(r"([A-Za-z])\s*[@(]?\s*((?:protein|any|peptide)?\s*[nc]-?term)\)?", s, re.I)
            if m:
                residues.append(m.group(1).upper())
                terminus, position = _TERMINI.get(m.group(2).lower().replace("peptide ", "any ").strip(),
                                                  ("N-term", "Any N-term"))
    residues = list(dict.fromkeys(residues))
    if residues and position is None:
        # a residue that Unimod only allows at a terminus (Gln->pyro-Glu: Q at Any N-term)
        specs = [s for s in ex_u.get("sites", []) if s["site"] == residues[0]]
        if specs and all(s["position"] != "Anywhere" for s in specs) and len(residues) == 1:
            position = specs[0]["position"]
            terminus = "N-term" if "N-term" in position else "C-term" if "C-term" in position else None
        else:
            position = "Anywhere"
    psimod = ex_u.get("psimod") or {}
    keys = []
    if len(residues) == 1:
        r = residues[0]
        if terminus:
            keys.append(f"{r}@{terminus}")
        keys += [r, f"{r}@N-term", f"{r}@C-term"] if not terminus else [r]
        keys.append("*")
    elif terminus and not residues:
        keys += [f"*@{terminus}", "*"]
    else:
        keys.append("*")
    if not sites_in and "*" not in psimod and len(psimod) == 1:
        keys.append(next(iter(psimod)))          # only one PSI-MOD equivalent exists (GG -> K)
    chosen = next((psimod[k] for k in keys if k in psimod), None)
    base = idx.get(chosen["accession"]) if chosen else None
    out = _copy(base if base else u)
    out["extra"].update({
        "unimod_accession": u["accession"], "unimod_name": u["name"], "mono_mass": ex_u.get("mono_mass"),
        "site": ",".join(residues) if residues else None, "position": position, "fixed": fixed,
    })
    if not residues:
        out["extra"]["site"] = None
    return out


# ---------------------------------------------------------------- sensible defaults the UI can propose
_ACQ = [  # (pattern on the acquisition string, accession) - first match wins
    (r"dia-?pasef", "PRIDE:0000650"), (r"swath", "PRIDE:0000447"), (r"^hdms?e$|hdmse", "PRIDE:0000452"),
    (r"^ms\s?e$|^mse\b", "PRIDE:0000451"), (r"pacific", "PRIDE:0000453"), (r"all[- ]?ion|^aif$", "PRIDE:0000454"),
    (r"^dia\b|data[- ]independent", "PRIDE:0000450"), (r"^dda\b|data[- ]dependent|dda-?pasef|shotgun", "PRIDE:0000627"),
    (r"^prm\b|parallel reaction", "PRIDE:0000629"), (r"^(srm|mrm)\b|selected reaction|multiple reaction", "PRIDE:0000630"),
    (r"top[- ]?down", "PRIDE:0000427"), (r"imaging|maldi[- ]?imaging|^msi$", "MS:1002521"),
]
_EXP_HINTS = [
    (r"cross[- ]?link|xl-?ms|clms|dsso|dss\b|bs3", "PRIDE:0000430"),
    (r"ap-?ms|affinity purification|pull[- ]?down|co-?ip|immunoprecipitation", "PRIDE:0000431"),
    (r"top[- ]?down", "PRIDE:0000427"), (r"immunopeptid|hla|mhc", "PRIDE:0000649"),
    (r"metaprote", "PRIDE:0000648"), (r"proteogenom", "PRIDE:0000647"), (r"glyco", "PRIDE:0000665"),
    (r"imaging", "MS:1002521"), (r"olink", "PRIDE:0000637"), (r"somascan", "PRIDE:0000636"),
    (r"gel[- ]based|2-?de\b|2d gel", "PRIDE:0000305"),
]


def _terms_for(kind: str, accessions) -> list[dict]:
    idx = _index(kind)
    out, seen = [], set()
    for a in accessions:
        t = idx.get(a)
        if t and a not in seen:
            seen.add(a)
            out.append(_copy(t))
    return out


def _as_list(x) -> list[str]:
    if not x:
        return []
    if isinstance(x, str):
        return [p for p in re.split(r"[;,|]", x) if p.strip()]
    return [str(v) for v in x if v]


def experiment_type_for(acquisition: str, labels=None) -> list[dict]:
    """Experiment type(s) to propose: "DDA" -> Data-dependent acquisition (PRIDE:0000627), "DIA" -> Data-independent
    acquisition (PRIDE:0000450), "diaPASEF", "SWATH", "PRM", "SRM"/"MRM", "top-down", "MSE"... ``labels`` may carry
    extra study hints ("cross-linking", "AP-MS", "immunopeptidomics", "metaproteomics", "glyco"...). Unknown -> []."""
    acc = []
    a = (acquisition or "").strip().lower()
    if a:
        for pat, x in _ACQ:
            if re.search(pat, a):
                acc.append(x)
                break
    for h in _as_list(labels) + ([a] if a else []):
        for pat, x in _EXP_HINTS:
            if re.search(pat, h.lower()):
                acc.append(x)
    return _terms_for("experiment_type", acc)


_LABEL_QUANT = [
    (r"tmt|tandem mass tag", "PRIDE:0000314"), (r"itraq", "PRIDE:0000530"), (r"silac", "PRIDE:0000315"),
    (r"dimethyl|\bdml\b", "PRIDE:0000513"), (r"mtraq|plexdia", "PRIDE:0000846"), (r"18o|o18", "PRIDE:0000318"),
    (r"\bicat\b", "PRIDE:0000319"), (r"\bicpl\b", "PRIDE:0000321"), (r"\baqua\b", "PRIDE:0000320"),
    (r"15n|n15", "PRIDE:0000620"), (r"13c|c13", "PRIDE:0000621"),
]
_DDA_LFQ = r"maxquant|fragpipe|msfragger|ionquant|proteome discoverer|minora|peaks|progenesis|mascot distiller|" \
           r"proline|openms|flashlfq|lfq"
_SPC = r"spectral count|spectrum count|scaffold|nsaf|empai"


def quantification_for(engine: str | None, labels=None) -> list[dict]:
    """Quantification method(s) to propose from the search/quantification engine and the sample labels:
    TMT -> PRIDE:0000314, iTRAQ -> PRIDE:0000530 (the tool's PRIDE:0000313 is obsolete), SILAC, dimethyl, mTRAQ...;
    no labels -> label free: "MS1 intensity based label-free quantification method" (PRIDE:0000425) for DDA
    intensity engines (MaxQuant, FragPipe...), "Spectrum counting" for spectral-count tools, otherwise "Label free"
    (PRIDE:0000312, e.g. DIA-NN, Spectronaut). Nothing known -> []."""
    labs = [x.lower() for x in _as_list(labels)]
    eng = (engine or "").strip().lower()
    acc = []
    for lab in labs:
        for pat, x in _LABEL_QUANT:
            if re.search(pat, lab):
                acc.append(x)
    if not acc:
        if not eng and not labs:
            return []
        if re.search(_SPC, eng):
            acc.append("PRIDE:0000436")
        elif re.search(_DDA_LFQ, eng) and not re.search(r"dia", eng):
            acc.append("PRIDE:0000425")
        else:
            acc.append("PRIDE:0000312")
    return _terms_for("quantification", acc)
