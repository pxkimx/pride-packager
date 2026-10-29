"""Quick check of this installation:  python -m server.selftest   (a few seconds, uses a temporary folder)."""
from __future__ import annotations

import os
import sys
import tempfile
from pathlib import Path


def main() -> int:
    tmp = Path(tempfile.mkdtemp(prefix="pp_selftest_"))
    os.environ["PP_HOME"] = str(tmp / "home")
    from . import common, detect, package, vocab
    ok = True

    def check(name, cond):
        nonlocal ok
        print(("PASS  " if cond else "FAIL  ") + name)
        ok &= bool(cond)

    check("vocabulary: human -> NCBI 9606", vocab.search("species", "human", limit=1)[0]["accession"] == "9606")
    check("vocabulary: Orbitrap Astral -> MS:1003378", (vocab.instrument_from_model("Orbitrap Astral") or {}).get("accession") == "MS:1003378")
    d = tmp / "data"
    (d / "out").mkdir(parents=True)
    (d / "Run 1.raw").write_bytes(os.urandom(5000))
    (d / "out" / "report.tsv").write_text("File.Name\tRun\tPrecursor.Id\tModified.Sequence\tStripped.Sequence\na\tr\tPEPTIDEK2\tPEPTIDEK\tPEPTIDEK\n")
    (d / "db.fasta").write_text(">sp|P1|X test\nMPEPTIDEK\n")
    check("file recognition", detect.classify(d / "out" / "report.tsv")["engine"] == "DIA-NN" and detect.classify(d / "Run 1.raw")["type"] == "RAW")
    p = common.new_project("Self-test")
    package.add_files(p, [str(d)])
    md = p["metadata"]
    md.update(project_title="Self-test project title long enough to pass", project_description="x" * 60,
              sample_processing_protocol="x" * 60, data_processing_protocol="x" * 60, keywords="a, b, c",
              submitter_name="A", submitter_email="a@b.org", submitter_affiliation="L", submitter_pride_login="a@b.org",
              lab_head_name="B", lab_head_email="b@b.org", lab_head_affiliation="L")
    for k, kind, q in (("species", "species", "human"), ("tissue", "tissue", "not applicable"), ("instrument", "instrument", "astral"),
                       ("experiment_type", "experiment_type", "data-independent"), ("modification", "modification", "carbamidomethyl")):
        md[k] = vocab.search(kind, q, limit=1)
    check("plan: PARTIAL and ready", package.plan(p)["submission_type"] == "PARTIAL" and package.plan(p)["ready"])

    class J:
        def progress(self, *a): pass
        def check(self): pass
        def cancelled(self): return False
    b = package.build(J(), p, str(tmp / "pkg"))
    check("build: submission.px + checksum.txt", (tmp / "pkg" / "submission.px").exists() and (tmp / "pkg" / "checksum.txt").exists() and b["files"] == 3)
    from . import tools
    try:
        t = tools.thermorawfileparser()
        check(f"ThermoRawFileParser available ({t})", True)
    except Exception as e:  # noqa: BLE001 - downloaded on first use; not having it yet is not a failure
        print(f"NOTE  ThermoRawFileParser not available yet: {e}")
    print("SELFTEST", "PASSED" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
