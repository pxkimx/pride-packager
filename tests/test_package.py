"""Plan, names, submission.px, checksum.txt and Build on small synthetic files (seconds)."""
from __future__ import annotations

import hashlib
import os
from pathlib import Path

import pytest


@pytest.fixture()
def env(tmp_path, monkeypatch):
    monkeypatch.setenv("PP_HOME", str(tmp_path / "home"))
    import importlib
    from server import common, package
    importlib.reload(common)
    importlib.reload(package)
    data = tmp_path / "data"
    (data / "search").mkdir(parents=True)
    (data / "My Run 1.raw").write_bytes(b"\x01\xa1F\x00i\x00n\x00n" + os.urandom(4000))
    (data / "My Run 2.raw").write_bytes(b"\x01\xa1F\x00i\x00n\x00n" + os.urandom(4000))
    (data / "search" / "report.tsv").write_text("File.Name\tRun\tPrecursor.Id\tModified.Sequence\tStripped.Sequence\n"
                                                "a\tr\tPEPTIDEK2\tPEPTIDEK\tPEPTIDEK\n")
    (data / "search" / "report.pg_matrix.tsv").write_text("Protein.Group\tGenes\ta\nP1\tG\t1\n")
    (data / "db.fasta").write_text(">sp|P1|X_HUMAN test\nMPEPTIDEK\n")
    (data / "copy").mkdir()
    (data / "copy" / "db.fasta").write_text(">sp|P1|X_HUMAN test\nMPEPTIDEK\n")       # identical copy elsewhere
    return common, package, data, tmp_path


def fill(p):
    md = p["metadata"]
    md.update(project_title="A test project title that is long enough", project_description="d" * 60,
              sample_processing_protocol="s" * 60, data_processing_protocol="p" * 60, keywords="a, b, c",
              submitter_name="A B", submitter_email="a@b.org", submitter_affiliation="Lab",
              submitter_pride_login="a@b.org", lab_head_name="C D", lab_head_email="c@d.org", lab_head_affiliation="Lab")
    md["species"] = [{"cv": "NEWT", "accession": "9606", "name": "Homo sapiens (Human)"}]
    md["tissue"] = [{"cv": "PRIDE", "accession": "PRIDE:0000442", "name": "Tissue not applicable to dataset"}]
    md["instrument"] = [{"cv": "MS", "accession": "MS:1003378", "name": "Orbitrap Astral"}]
    md["experiment_type"] = [{"cv": "PRIDE", "accession": "PRIDE:0000450", "name": "Data-independent acquisition"}]
    md["modification"] = [{"cv": "MOD", "accession": "MOD:01060", "name": "S-carboxamidomethyl-L-cysteine"}]


def test_detect_names_and_duplicates(env):
    common, package, data, _ = env
    p = common.new_project("Test")
    r = package.add_files(p, [str(data)])
    names = {f["name"]: f for f in p["files"]}
    assert names["My Run 1.raw"]["type"] == "RAW" and names["My Run 1.raw"]["target"] == "My_Run_1.raw"
    assert names["report.tsv"]["engine"] == "DIA-NN" and names["report.tsv"]["type"] == "SEARCH"
    assert names["report.pg_matrix.tsv"]["type"] == "QUANT"
    assert len(r["duplicates"]) == 1                                   # the identical FASTA copy
    targets = [f["target"].lower() for f in package.included(p)]
    assert len(targets) == len(set(targets))


def test_plan_partial_then_complete(env):
    common, package, data, tmp = env
    p = common.new_project("Test")
    package.add_files(p, [str(data)])
    pl = package.plan(p)
    assert pl["submission_type"] == "PARTIAL"
    assert any(a["id"] == "make_standard" for a in pl["actions"])
    assert not pl["ready"]                                             # metadata missing
    fill(p)
    assert package.plan(p)["ready"]
    mzt = tmp / "x.mzTab"
    mzt.write_text("MTD\tmzTab-version\t1.0.0\n")
    package.add_files(p, [str(mzt)])
    assert package.plan(p)["submission_type"] == "COMPLETE"


def test_build_px_checksums(env):
    common, package, data, tmp = env
    p = common.new_project("Test")
    package.add_files(p, [str(data)])
    fill(p)

    class J:
        def progress(self, *a): pass
        def check(self): pass
        def cancelled(self): return False
    out = tmp / "pkg"
    b = package.build(J(), p, str(out), mode="link")
    assert b["linked"] >= 4 and b["copied"] == 0
    raw = out / "raw" / "My_Run_1.raw"
    assert raw.exists() and os.stat(raw).st_ino == os.stat(data / "My Run 1.raw").st_ino     # hard link, no copy
    px = (out / "submission.px").read_text().splitlines()
    assert "MTD\tsubmission_type\tPARTIAL" in px
    assert any(l.startswith("MTD\treason_for_partial\t") for l in px)
    assert "MTD\tspecies\t[NEWT, 9606, Homo sapiens (Human), ]" in px
    fme = [l.split("\t") for l in px if l.startswith("FME")]
    search = [r for r in fme if r[2] == "search"][0]
    raws = {r[1] for r in fme if r[2] == "raw"}
    assert set(search[4].split(",")) == raws                           # PARTIAL: SEARCH maps to the RAW files
    for r in fme:
        assert Path(r[3]).exists()
    ck = (out / "checksum.txt").read_text().splitlines()
    assert ck[0].startswith("#")
    rows = dict(l.split("\t") for l in ck[1:])
    assert rows["My_Run_1.raw"] == hashlib.sha1(raw.read_bytes()).hexdigest()
    assert len(rows) == len(fme)
    assert (out / "README.md").exists()


def test_rebuild_into_new_folder(env):
    common, package, data, tmp = env
    p = common.new_project("Test")
    package.add_files(p, [str(data)])
    fill(p)
    p["samples"] = [{"file": f["id"], "source_name": f["name"]} for f in package.included(p, "RAW")]

    class J:
        def progress(self, *a): pass
        def check(self): pass
        def cancelled(self): return False
    package.build(J(), p, str(tmp / "one"))
    import shutil
    shutil.rmtree(tmp / "one")
    b = package.build(J(), p, str(tmp / "two"))
    assert (tmp / "two" / "experimental_design").exists() and b["files"] >= 6
