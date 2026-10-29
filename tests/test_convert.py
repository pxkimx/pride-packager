"""Tests for server/convert.py and server/tools.py with small synthetic files (run in seconds).

Run from source/:  "$HOME/Library/Application Support/PRIDEPackager/venv/bin/python" -m pytest tests/test_convert.py -q
"""
import hashlib
import os
import re
import sqlite3
import sys
import tempfile
from pathlib import Path

os.environ.setdefault("PP_HOME", tempfile.mkdtemp(prefix="pp_test_home_"))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd  # noqa: E402
import pytest  # noqa: E402

from server import common, convert  # noqa: E402

# ------------------------------------------------------------------------------------------------ fixtures
PROTEINS = {
    "sp|P00001|PROA_TEST": ("Protein A", "MPEPTIDEKAAMCDEFKLLGGSSARVVTTYYNK"),
    "sp|P00002|PROB_TEST": ("Protein B", "MQQWWEEKPEPTIDEKGGHHIIR"),
    "sp|P00003|PROC_TEST": ("Protein C", "MNNPPLLAAKCCDDEEFR"),
}
# modified sequence, charge, Protein.Ids, Protein.Group, proteotypic
ROWS = [
    ("PEPTIDEK", 2, "P00001;P00002", "P00001;P00002", 0),
    ("AAMC(UniMod:4)DEFK", 2, "P00001", "P00001", 1),
    ("AAM(UniMod:35)C(UniMod:4)DEFK", 2, "P00001", "P00001", 1),
    ("LLGGSSAR", 2, "P00001", "P00001", 1),
    ("LLGGSSAR", 3, "P00001", "P00001", 1),
    ("VVTTYYNK", 2, "P00001", "P00001", 1),
    ("VVT(UniMod:21)TYYNK", 2, "P00001", "P00001", 1),
    ("QQWWEEK", 2, "P00002", "P00002", 1),
    ("GGHHIIR", 2, "P00002", "P00002", 1),
    ("GGHHIIR", 3, "P00002", "P00002", 1),
    ("NNPPLLAAK", 2, "P00003", "P00003", 1),
    ("C(UniMod:4)C(UniMod:4)DDEEFR", 2, "P00003", "P00003", 1),
    ("(UniMod:1)PEPTIDEK", 2, "P00001;P00002", "P00001;P00002", 0),
]
N_CYCLES, WIN_LO, WIN_W, N_WIN = 6, 200.0, 100.0, 10


def spectra_layout():
    """1 MS1 + 10 DIA windows of 100 m/z per cycle."""
    out, scan = [], 0
    for c in range(N_CYCLES):
        scan += 1
        out.append({"scan": scan, "ms": 1, "rt": round(scan * 0.01, 4)})
        for w in range(N_WIN):
            scan += 1
            t = WIN_LO + WIN_W * w + WIN_W / 2
            out.append({"scan": scan, "ms": 2, "rt": round(scan * 0.01, 4), "target": t, "off": WIN_W / 2})
    return out


def write_mzml(path: Path, spectra, run_id="run", indexed=True):
    head = ['<?xml version="1.0" encoding="utf-8"?>']
    if indexed:
        head.append('<indexedmzML xmlns="http://psi.hupo.org/ms/mzml" '
                    'xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">')
    head.append(f'<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0" id="{run_id}">')
    head.append('<cvList count="2"><cv id="MS" fullName="PSI-MS" URI="x"/><cv id="UO" fullName="UO" URI="y"/></cvList>')
    head.append('<fileDescription><fileContent><cvParam cvRef="MS" accession="MS:1000580" name="MSn spectrum" value=""/>'
                '</fileContent><sourceFileList count="1"><sourceFile id="RAW1" name="x.raw" location="file:///x">'
                '<cvParam cvRef="MS" accession="MS:1000768" name="Thermo nativeID format" value=""/>'
                '<cvParam cvRef="MS" accession="MS:1000563" name="Thermo RAW format" value=""/></sourceFile>'
                '</sourceFileList></fileDescription>')
    head.append('<referenceableParamGroupList count="1"><referenceableParamGroup id="CommonInstrumentParams">'
                '<cvParam cvRef="MS" accession="MS:1003378" name="Orbitrap Astral" value=""/>'
                '<cvParam cvRef="MS" accession="MS:1000529" name="instrument serial number" value="TEST1"/>'
                '</referenceableParamGroup></referenceableParamGroupList>')
    head.append('<softwareList count="1"><software id="ThermoRawFileParser" version="2.0.0.0">'
                '<cvParam cvRef="MS" accession="MS:1003145" name="ThermoRawFileParser" value=""/></software></softwareList>')
    head.append('<instrumentConfigurationList count="1"><instrumentConfiguration id="IC1">'
                '<referenceableParamGroupRef ref="CommonInstrumentParams"/></instrumentConfiguration>'
                '</instrumentConfigurationList>')
    head.append('<dataProcessingList count="1"><dataProcessing id="dp"><processingMethod order="0" '
                'softwareRef="ThermoRawFileParser"><cvParam cvRef="MS" accession="MS:1000544" '
                'name="Conversion to mzML" value=""/></processingMethod></dataProcessing></dataProcessingList>')
    head.append(f'<run id="{run_id}" defaultInstrumentConfigurationRef="IC1" startTimeStamp="2026-01-01T00:00:00Z">')
    head.append(f'<spectrumList count="{len(spectra)}" defaultDataProcessingRef="dp">')
    buf = ("\n".join(head) + "\n").encode()
    offsets = []
    for i, s in enumerate(spectra):
        sid = f"controllerType=0 controllerNumber=1 scan={s['scan']}"
        offsets.append((sid, len(buf)))
        x = [f'<spectrum id="{sid}" index="{i}" defaultArrayLength="0">',
             f'<cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="{s["ms"]}"/>',
             '<cvParam cvRef="MS" accession="MS:1000130" name="positive scan" value=""/>',
             '<scanList count="1"><cvParam cvRef="MS" accession="MS:1000795" name="no combination" value=""/><scan>',
             f'<cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{s["rt"]}" '
             'unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/>',
             '<cvParam cvRef="MS" accession="MS:1000512" name="filter string" value="FTMS + c NSI Full ms'
             + (f'2 {s["target"]:.4f}@hcd25.00' if s["ms"] == 2 else '') + ' [150-2000]"/>',
             '</scan></scanList>']
        if s["ms"] == 2:
            x.append('<precursorList count="1"><precursor><isolationWindow>'
                     f'<cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="{s["target"]}"/>'
                     f'<cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="{s["off"]}"/>'
                     f'<cvParam cvRef="MS" accession="MS:1000829" name="isolation window upper offset" value="{s["off"]}"/>'
                     '</isolationWindow><activation><cvParam cvRef="MS" accession="MS:1000422" '
                     'name="beam-type collision-induced dissociation" value=""/></activation></precursor></precursorList>')
        x.append('<binaryDataArrayList count="0"/></spectrum>')
        buf += ("\n".join(x) + "\n").encode()
    buf += b"</spectrumList>\n</run>\n</mzML>\n"
    if indexed:
        idx_off = len(buf)
        buf += b'<indexList count="1">\n<index name="spectrum">\n'
        for sid, off in offsets:
            buf += f'<offset idRef="{sid}">{off}</offset>\n'.encode()
        buf += b"</index>\n</indexList>\n"
        buf += f"<indexListOffset>{idx_off}</indexListOffset>\n<fileChecksum>".encode()
        buf += hashlib.sha1(buf).hexdigest().encode() + b"</fileChecksum>\n</indexedmzML>\n"
    path.write_bytes(buf)
    return path


def write_fasta(path: Path, extra=""):
    path.write_text("".join(f">{a} {d}\n{s[:20]}\n{s[20:]}\n" for a, (d, s) in PROTEINS.items()) + extra)
    return path


def report_rows(run="runA", fname="runA.mzML", with_scan=True):
    spectra = spectra_layout()
    ms2 = [s for s in spectra if s["ms"] == 2]
    rows = []
    for i, (modseq, z, ids, grp, prot) in enumerate(ROWS):
        seq, mods = convert.parse_modseq(modseq)
        mz = convert._calc_mz(seq, mods, z)
        cyc = i % N_CYCLES
        w = int((mz - WIN_LO) // WIN_W)
        assert 0 <= w < N_WIN, (modseq, mz)
        k = cyc * N_WIN + w                         # index among MS2 spectra (DIA-NN's MS2.Scan)
        r = {"File.Name": f"C:\\data\\{fname}", "Run": run, "Protein.Group": grp, "Protein.Ids": ids,
             "Protein.Names": "", "Genes": "", "Modified.Sequence": modseq, "Stripped.Sequence": seq,
             "Precursor.Id": f"{modseq}{z}", "Precursor.Charge": z, "Q.Value": 0.0005 * (i + 1),
             "PEP": 0.01 * (i + 1), "Global.Q.Value": 0.0005 * (i + 1), "PG.Q.Value": 0.002 if grp != "P00003" else 0.02,
             "Proteotypic": prot, "Precursor.Quantity": 1000.0 + i, "RT": ms2[k]["rt"], "CScore": 0.9,
             "Precursor.Mz": mz}
        if with_scan:
            r["MS2.Scan"] = k
        rows.append(r)
    # two precursors in one spectrum (DIA): the first pair of rows that fall in the same isolation window
    win = [int((r["Precursor.Mz"] - WIN_LO) // WIN_W) for r in rows]
    a, b = next((a, b) for a in range(len(rows)) for b in range(a + 1, len(rows)) if win[a] == win[b])
    rows[b]["RT"] = rows[a]["RT"]
    if with_scan:
        rows[b]["MS2.Scan"] = rows[a]["MS2.Scan"]
    return rows


@pytest.fixture()
def data(tmp_path):
    spectra = spectra_layout()
    mz_a = write_mzml(tmp_path / "runA.mzML", spectra, "runA")
    fa = write_fasta(tmp_path / "db.fasta")
    rows = report_rows()
    rep = tmp_path / "report.tsv"
    pd.DataFrame(rows).to_csv(rep, sep="\t", index=False)
    return {"dir": tmp_path, "mzml": mz_a, "fasta": fa, "report": rep, "rows": rows, "spectra": spectra}


# ------------------------------------------------------------------------------------------------ DIA-NN conversion
def test_tsv_with_mzml(data, tmp_path):
    out = tmp_path / "out"
    r = convert.diann_to_standard(data["report"], data["fasta"], out, "test run", peak_files=[data["mzml"]])
    assert r["n_psms"] == len(ROWS)
    assert r["n_peptides"] == len({x[0] for x in ROWS})
    assert r["n_proteins"] == 4                  # groups P00001;P00002, P00001, P00002, P00003
    assert r["n_proteins_passing"] == 3          # P00003 group has PG.Q.Value 0.02
    assert r["n_db_sequences"] == 3
    assert r["spectrum_reference"] == "MS2.Scan nativeID"
    assert r["complete_ok"] is True
    n_spec = len({row["MS2.Scan"] for row in data["rows"]})
    assert n_spec < len(ROWS) and r["n_spectra"] == n_spec    # precursors sharing a DIA spectrum are grouped
    assert Path(r["mzid"]).name == "test_run.mzid"
    v = convert.validate_mzid(r["mzid"], peak_files=[data["mzml"]])
    assert v["ok"], v
    assert v["version"] == "1.1.0" and v["schema_ok"] is True
    assert v["missing_refs"]["count"] == 0
    assert v["isolation_window_check"]["outside"] == 0
    assert v["n_spectrum_identifications"] == len(ROWS)
    t = convert.validate_mztab(r["mztab"])
    assert t["ok"], t
    assert t["mode"] == "Summary" and t["type"] == "Identification"
    assert t["n_prt"] == 4
    # PEPTIDEK maps to two proteins -> two PSM lines for two rows
    assert t["n_psm"] == len(ROWS) + 2
    assert r["validation"]["mzid"]["ok"] and r["validation"]["mztab"]["ok"]
    # no log: defaults are assumed and said so
    assert any("Search settings assumed" in w for w in r["warnings"])
    txt = Path(r["mzid"]).read_text()
    assert 'xmlns="http://psidev.info/psi/pi/mzIdentML/1.1"' in txt and 'version="1.1.0"' in txt
    assert 'accession="UNIMOD:35"' in txt and 'accession="UNIMOD:21"' in txt and 'location="0"' in txt
    # spectrum of row 3 (LLGGSSAR2): k-th MS2 spectrum
    k = data["rows"][3]["MS2.Scan"]
    ms2 = [s for s in data["spectra"] if s["ms"] == 2]
    assert f'spectrumID="controllerType=0 controllerNumber=1 scan={ms2[k]["scan"]}"' in txt


def test_settings_from_log(data, tmp_path):
    (data["dir"] / "report.log.txt").write_text(
        "DIA-NN 1.8.1 (Data-Independent Acquisition by Neural Networks)\n"
        "diann.exe --f runA.mzML --fasta db.fasta --cut K*,R*,!*P --missed-cleavages 1 --unimod4 "
        "--var-mod UniMod:35,15.994915,M --var-mod UniMod:21,79.966331,STY --var-mod UniMod:1,42.010565,*n "
        "--qvalue 0.01 --mass-acc 12 --mass-acc-ms1 6 --met-excision\n")
    r = convert.diann_to_standard(data["report"], data["fasta"], tmp_path / "o", "x", peak_files=[data["mzml"]])
    s = r["settings_used"]
    assert s["cut"] == "K*,R*,!*P" and s["missed_cleavages"] == 1 and s["ms2_ppm"] == 12 and s["ms1_ppm"] == 6
    assert {m["uid"] for m in s["var_mods"]} == {35, 21, 1} and [m["uid"] for m in s["fixed_mods"]] == [4]
    assert not any("assumed" in w for w in r["warnings"]) or all("tolerance" not in w for w in r["warnings"])
    txt = Path(r["mzid"]).read_text()
    assert 'name="Trypsin"' in txt and "ParentTolerance" in txt and "MS:1002057" in txt
    assert convert.validate_mzid(r["mzid"])["schema_ok"]
    tab = Path(r["mztab"]).read_text()
    assert "variable_mod[1]-site\tM" in tab and "Protein N-term" in tab
    assert convert.validate_mztab(r["mztab"])["ok"]


def test_parquet_2x_rt_resolution(data, tmp_path):
    rows = report_rows(with_scan=False)
    df = pd.DataFrame(rows).drop(columns=["File.Name", "CScore"])
    df["Run.Index"] = 0
    df["Decoy"] = 0
    extra = df.iloc[[0]].copy()
    extra["Decoy"] = 1                      # a decoy: dropped
    extra2 = df.iloc[[2]].copy()
    extra2["Q.Value"] = 0.2                 # above 1%: dropped
    df = pd.concat([df, extra, extra2], ignore_index=True)
    pq = data["dir"] / "report.parquet"
    df.to_parquet(pq, index=False)
    r = convert.diann_to_standard(pq, data["fasta"], tmp_path / "o", "pq", peak_files={"runA": data["mzml"]})
    assert r["n_psms"] == len(ROWS)
    assert r["diann_version"] == "2.x"
    assert r["spectrum_reference"] == "retention time + isolation window"
    assert r["complete_ok"] is True
    v = convert.validate_mzid(r["mzid"], peak_files=[data["mzml"]])
    assert v["ok"] and v["missing_refs"]["count"] == 0 and v["isolation_window_check"]["outside"] == 0
    # without the mzML: referenced by RT only, flagged
    r2 = convert.diann_to_standard(pq, data["fasta"], tmp_path / "o2", "pq")
    assert r2["spectrum_reference"] == "retention time" and r2["complete_ok"] is False
    assert any("COMPLETE" in w for w in r2["warnings"])
    assert convert.validate_mzid(r2["mzid"])["schema_ok"]
    assert convert.validate_mztab(r2["mztab"])["ok"]


def test_multiple_runs(data, tmp_path):
    mz_b = write_mzml(data["dir"] / "runB.mzML", data["spectra"], "runB")
    rows = report_rows() + report_rows(run="runB", fname="runB.mzML")
    rep = data["dir"] / "two.tsv"
    pd.DataFrame(rows).to_csv(rep, sep="\t", index=False)
    r = convert.diann_to_standard(rep, data["fasta"], tmp_path / "o", "two", peak_files=[data["mzml"], mz_b])
    assert [x["run"] for x in r["runs"]] == ["runA", "runB"]
    assert r["n_psms"] == 2 * len(ROWS) and r["n_peptides"] == len({x[0] for x in ROWS})
    v = convert.validate_mzid(r["mzid"], peak_files={"runA.mzML": data["mzml"], "runB.mzML": mz_b})
    assert v["ok"] and v["spectra_data_locations"] == ["runA.mzML", "runB.mzML"], v
    t = convert.validate_mztab(r["mztab"])
    assert t["ok"] and len(t["ms_runs"]) == 2
    head = Path(r["mztab"]).read_text().split("PRH\t", 1)[1].split("\n", 1)[0]
    assert "num_psms_ms_run[2]" in head


def test_unknown_modification(data, tmp_path):
    rows = report_rows()
    rows[5]["Modified.Sequence"] = "VVTTYY(UniMod:999999)NK"
    rows[5]["Precursor.Id"] = "VVTTYY(UniMod:999999)NK2"
    pd.DataFrame(rows).to_csv(data["report"], sep="\t", index=False)
    r = convert.diann_to_standard(data["report"], data["fasta"], tmp_path / "o", "u", peak_files=[data["mzml"]])
    assert any("UniMod:999999" in w for w in r["warnings"])
    assert "MS:1001460" in Path(r["mzid"]).read_text()
    assert convert.validate_mzid(r["mzid"])["schema_ok"]


def test_missing_columns_message(tmp_path, data):
    bad = tmp_path / "matrix.tsv"
    bad.write_text("Protein.Group\tSample1\nP1\t5\n")
    with pytest.raises(common.UserFacingError, match="DIA-NN main report"):
        convert.diann_to_standard(bad, data["fasta"], tmp_path / "o", "x")


def test_cancel(data, tmp_path):
    job = common.Job("convert", "p", "t")
    job.cancel()
    with pytest.raises(common.Cancelled):
        convert.diann_to_standard(data["report"], data["fasta"], tmp_path / "o", "x", job=job)


def test_job_progress(data, tmp_path):
    job = common.Job("convert", "p", "t")
    convert.diann_to_standard(data["report"], data["fasta"], tmp_path / "o", "x", peak_files=[data["mzml"]], job=job)
    assert job.fraction == 1.0 and len(job.log) >= 3


# ------------------------------------------------------------------------------------------------ validators
def test_validate_mzml(data, tmp_path):
    q = convert.validate_mzml(data["mzml"], quick=True)
    assert q["ok"] and q["indexed"] and q["sha1_ok"] is True and q["n_spectra"] == len(data["spectra"])
    assert q["native_id_format"] == "Thermo nativeID format" and q["instrument"] == "Orbitrap Astral"
    f = convert.validate_mzml(data["mzml"], quick=False)
    assert f["ok"] and f["sha1_ok"] is True and f["n_spectra"] == len(data["spectra"]), f
    # one changed byte inside a spectrum: checksum fails
    b = bytearray(data["mzml"].read_bytes())
    i = b.index(b'value="0.02"')
    b[i + 9] = ord("3")
    bad = tmp_path / "bad.mzML"
    bad.write_bytes(bytes(b))
    assert convert.validate_mzml(bad, quick=False)["sha1_ok"] is False
    assert not convert.validate_mzml(bad, quick=True)["ok"]
    # not indexed: fine, with a warning
    plain = write_mzml(tmp_path / "plain.mzML", data["spectra"], indexed=False)
    p = convert.validate_mzml(plain, quick=False)
    assert p["ok"] and not p["indexed"] and p["n_spectra"] == len(data["spectra"])
    assert any("not an indexed" in w for w in p["warnings"])
    # truncated file
    cut = tmp_path / "cut.mzML"
    cut.write_bytes(data["mzml"].read_bytes()[: len(data["mzml"].read_bytes()) // 2])
    assert not convert.validate_mzml(cut, quick=False)["ok"]


def test_validate_mzid_finds_wrong_spectra(data, tmp_path):
    r = convert.diann_to_standard(data["report"], data["fasta"], tmp_path / "o", "w", peak_files=[data["mzml"]])
    txt = Path(r["mzid"]).read_text()
    # shift every reference by one scan (the bug of reading MS2.Scan as a scan number)
    shifted = re.sub(r'spectrumID="controllerType=0 controllerNumber=1 scan=(\d+)"',
                     lambda m: f'spectrumID="controllerType=0 controllerNumber=1 scan={int(m.group(1)) + 1}"', txt)
    p = tmp_path / "shifted.mzid"
    p.write_text(shifted)
    v = convert.validate_mzid(p, peak_files=[data["mzml"]])
    assert v["schema_ok"] and not v["ok"]
    assert v["isolation_window_check"]["outside"] + v["isolation_window_check"]["not_ms2"] > 0
    # references to spectra that do not exist
    gone = re.sub(r"scan=(\d+)\"", lambda m: f'scan={int(m.group(1)) + 100000}"', txt)
    p.write_text(gone)
    v = convert.validate_mzid(p, peak_files=[data["mzml"]])
    assert v["missing_refs"]["count"] == r["n_spectra"] and len(v["missing_refs"]["examples"]) <= 10


def test_validate_mzid_schema_errors_and_streaming(data, tmp_path, monkeypatch):
    r = convert.diann_to_standard(data["report"], data["fasta"], tmp_path / "o", "s")
    txt = Path(r["mzid"]).read_text()
    broken = tmp_path / "broken.mzid"
    broken.write_text(txt.replace(' passThreshold="true"', "", 1))          # required attribute removed
    v = convert.validate_mzid(broken)
    assert v["schema_ok"] is False and v["schema_errors"] and not v["ok"]
    monkeypatch.setattr(convert, "SMALL_FILE", 0)                            # force the streaming schema path
    assert convert.validate_mzid(r["mzid"])["schema_ok"] is True
    v2 = convert.validate_mzid(broken)
    assert v2["schema_ok"] is False and "first error only" in v2["schema_errors"][0]
    # dangling reference
    dang = tmp_path / "dang.mzid"
    dang.write_text(re.sub(r'peptide_ref="PEP_QQWWEEK"', 'peptide_ref="PEP_NOPE"', txt, count=1))
    monkeypatch.setattr(convert, "SMALL_FILE", 10 ** 9)
    assert any("missing Peptide" in e for e in convert.validate_mzid(dang)["errors"])


def test_validate_mzid_12(data, tmp_path):
    r = convert.diann_to_standard(data["report"], data["fasta"], tmp_path / "o", "v12")
    txt = Path(r["mzid"]).read_text().replace("mzIdentML/1.1", "mzIdentML/1.2").replace(
        'version="1.1.0"', 'version="1.2.0"')
    p = tmp_path / "v12.mzid"
    p.write_text(txt)
    v = convert.validate_mzid(p)
    assert v["version"] == "1.2.0" and v["schema_ok"] is True, v["schema_errors"]


def test_validate_mztab_errors(data, tmp_path):
    r = convert.diann_to_standard(data["report"], data["fasta"], tmp_path / "o", "t")
    lines = Path(r["mztab"]).read_text().splitlines()
    lines = [ln for ln in lines if not ln.startswith("MTD\tpsm_search_engine_score[1]")]
    i = next(k for k, ln in enumerate(lines) if ln.startswith("PSM\t"))
    lines[i] = lines[i] + "\textra"
    p = tmp_path / "bad.mzTab"
    p.write_text("\n".join(lines) + "\n")
    v = convert.validate_mztab(p)
    assert not v["ok"]
    assert any("psm_search_engine_score[1]" in e for e in v["errors"])
    assert any("columns" in e for e in v["errors"])


def test_validate_fasta(tmp_path):
    ok = convert.validate_fasta(write_fasta(tmp_path / "a.fasta"))
    assert ok["ok"] and ok["n_sequences"] == 3 and not ok["decoys_present"] and not ok["invalid_chars"]
    f = write_fasta(tmp_path / "b.fasta", ">REV_sp|P00001|PROA_TEST\nKNYYTT\n>sp|P00002|PROB_TEST dup\nMK1-L\n>empty\n")
    v = convert.validate_fasta(f)
    assert v["ok"] and v["decoys_present"] and v["n_decoys"] == 1
    assert v["duplicate_accessions"] == ["sp|P00002|PROB_TEST"]
    assert set(v["invalid_chars"]) == {"1", "-"} and v["empty_sequences"] == 1
    bad = tmp_path / "c.fasta"
    bad.write_text("not a fasta\n")
    assert not convert.validate_fasta(bad)["ok"]


# ------------------------------------------------------------------------------------------------ metadata, zip, tools
def test_mzml_metadata(data):
    m = convert.raw_metadata(data["mzml"])
    assert m["supported"] and m["instrument_model"] == "Orbitrap Astral"
    assert m["instrument_cv"] == {"accession": "MS:1003378", "name": "Orbitrap Astral"}
    assert m["ms1_count"] == N_CYCLES and m["ms2_count"] == N_CYCLES * N_WIN
    assert m["acquisition_guess"]["mode"] == "DIA", m["acquisition_guess"]
    assert m["polarity"] == "positive" and "HCD" in m["fragmentation"]
    assert m["rt_range_min"][1] == pytest.approx(len(data["spectra"]) * 0.01)


def test_guess_dda():
    samples = [{"filter": f"FTMS + c NSI d Full ms2 {400 + i * 1.37:.4f}@hcd28.00 [100-2000]",
                "target": 400 + i * 1.37, "width": 1.4} for i in range(200)]
    g = convert._guess_acquisition(1000, 15000, samples)
    assert g["mode"] == "DDA" and "data-dependent" in g["reason"]


def test_bruker_wiff_other(tmp_path):
    d = tmp_path / "sample.d"
    d.mkdir()
    con = sqlite3.connect(d / "analysis.tdf")
    con.execute("CREATE TABLE GlobalMetadata (Key TEXT, Value TEXT)")
    con.executemany("INSERT INTO GlobalMetadata VALUES (?, ?)",
                    [("InstrumentName", "timsTOF Pro 2"), ("InstrumentSerialNumber", "1234"),
                     ("AcquisitionDateTime", "2025-01-01T10:00:00"), ("AcquisitionSoftware", "timsControl"),
                     ("AcquisitionSoftwareVersion", "4.0"), ("MzAcqRangeLower", "100"), ("MzAcqRangeUpper", "1700")])
    con.execute("CREATE TABLE Frames (Id INTEGER, Time REAL, Polarity TEXT, MsMsType INTEGER)")
    con.executemany("INSERT INTO Frames VALUES (?, ?, ?, ?)",
                    [(i, i * 0.1, "+", 0 if i % 10 == 0 else 9) for i in range(1, 200)])
    con.commit()
    con.close()
    m = convert.raw_metadata(d)
    assert m["supported"] is False and m["instrument_model"] == "timsTOF Pro 2"
    assert m["instrument_cv"]["accession"] == "MS:1003230"
    assert m["acquisition_guess"]["mode"] == "DIA" and m["polarity"] == "positive"
    w = tmp_path / "x.wiff"
    w.write_bytes(b"\0" * 10)
    mw = convert.raw_metadata(w)
    assert mw["supported"] is False and "wiff.scan" in mw["note"]
    o = tmp_path / "y.xyz"
    o.write_text("x")
    assert convert.raw_metadata(o)["supported"] is False


def test_zip_folder(tmp_path):
    d = tmp_path / "run1.d"
    (d / "sub").mkdir(parents=True)
    (d / "analysis.tdf").write_bytes(os.urandom(3000))
    (d / "sub" / "analysis.tdf_bin").write_bytes(os.urandom(50000))
    job = common.Job("zip", "p", "t")
    z = convert.zip_folder(d, tmp_path / "run1.d.zip", job=job)
    import zipfile
    with zipfile.ZipFile(z) as zf:
        assert sorted(zf.namelist()) == ["run1.d/analysis.tdf", "run1.d/sub/analysis.tdf_bin"]
        assert zf.read("run1.d/sub/analysis.tdf_bin") == (d / "sub" / "analysis.tdf_bin").read_bytes()
        assert all(i.compress_type == zipfile.ZIP_STORED for i in zf.infolist())
    assert job.fraction == 1.0
    job2 = common.Job("zip", "p", "t")
    job2.cancel()
    with pytest.raises(common.Cancelled):
        convert.zip_folder(d, tmp_path / "again.zip", job=job2)
    assert not (tmp_path / "again.zip").exists() and not list(tmp_path.glob(".again.zip*"))


def test_raw_to_mzml_rejects_other_files(tmp_path):
    f = tmp_path / "x.mzML"
    f.write_text("x")
    with pytest.raises(common.UserFacingError, match="not a Thermo .raw"):
        convert.raw_to_mzml(f, tmp_path)


def test_parse_modseq_and_unimod():
    seq, mods = convert.parse_modseq("(UniMod:1)M(UniMod:35)SC(UniMod:4)K")
    assert seq == "MSCK"
    assert [(m[0], m[4]) for m in mods] == [(0, 1), (1, 35), (3, 4)]
    assert convert.unimod(737) == ("TMT6plex", 229.162932)
    assert convert.unimod(1356)[0]                 # not in the built-in table: from the bundled UniMod tables
    assert convert.parse_modseq("PEP[+15.995]K")[1][0][2] == pytest.approx(15.995)


def test_xsd_files_bundled():
    for v in ("1.1.0", "1.2.0"):
        assert convert._schema(v) is not None


@pytest.mark.skipif(not Path.home().joinpath("Library/Application Support/MassSpecBench/tools/ThermoRawFileParser/"
                                            "ThermoRawFileParser").exists(), reason="ThermoRawFileParser not on this Mac")
def test_tools_finds_trfp():
    from server import tools
    p = tools.thermorawfileparser()
    assert p.exists() and tools._runs(p)
