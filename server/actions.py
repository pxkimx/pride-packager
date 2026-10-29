"""The steps the app runs for the user as background jobs: read raw files, create missing files, validate, build.

Generated files are written to the project's own `generated/` folder (in Application Support, normally the same
disk as the data) and linked into the package at Build, so nothing large is written twice.
"""
from __future__ import annotations

import re
import uuid
from pathlib import Path

from . import package
from .common import UserFacingError, load_project, project_dir, save_project

TITLES = {
    "read_raw": "Reading the raw files", "make_standard": "Creating mzTab / mzIdentML from the DIA-NN report",
    "make_mzml": "Creating mzML peak lists from the raw files", "validate": "Checking the files the way PRIDE will",
    "build": "Building the submission package",
}


def _gen_dir(pid: str) -> Path:
    d = project_dir(pid) / "generated"
    d.mkdir(parents=True, exist_ok=True)
    return d


def _targets(p, ids, pred):
    fs = [f for f in package.included(p) if pred(f)]
    return [f for f in fs if f["id"] in ids] if ids else fs


def _add_generated(p, path: Path, typ: str, role: str, info: dict, replaces_name: str | None = None) -> dict:
    # a second run replaces the file it made before
    p["files"] = [f for f in p["files"] if not (f.get("origin") == "generated" and f["path"] == str(path))]
    f = {"id": uuid.uuid4().hex[:8], "path": str(path), "name": path.name, "type": typ, "role": role, "engine": "",
         "needs_zip": False, "is_dir": False, "size": path.stat().st_size, "note": "", "origin": "generated",
         "inode": None, "info": info, "validation": None, "include": True, "target": ""}
    p["files"].append(f)
    return f


# ---------------------------------------------------------------- read raw files
def read_raw(job, pid, ids, options):
    from . import convert
    p = load_project(pid)
    raws = _targets(p, ids, lambda f: f["type"] == "RAW")
    if not raws:
        raise UserFacingError("There are no raw files to read.")
    guesses = []
    for k, f in enumerate(raws):
        job.progress(k / len(raws), f"Reading {f['name']} ({k + 1} of {len(raws)})")
        try:
            info = convert.raw_metadata(f["path"])
        except UserFacingError:
            raise
        except Exception as e:  # noqa: BLE001 - one unreadable file must not stop the others
            info = {"supported": False, "note": f"Could not read: {type(e).__name__}: {e}"}
        p = load_project(pid)
        ff = package.file_by_id(p, f["id"])
        ff["info"] = {**(ff.get("info") or {}), **info}
        g = info.get("acquisition_guess")
        if g:
            guesses.append(g.get("mode") or g.get("value") if isinstance(g, dict) else g)
        save_project(p)
    p = load_project(pid)
    if guesses and not p.get("acquisition"):
        p["acquisition"] = max(set(guesses), key=guesses.count)
        save_project(p)
    return {"files": len(raws), "acquisition": p.get("acquisition")}


# ---------------------------------------------------------------- DIA-NN report -> mzTab / mzIdentML
def _report_mods(report: Path) -> list[dict]:
    """Which UniMod modifications the report contains, and whether each looks fixed (on every such residue)."""
    import pandas as pd
    cols = ["Modified.Sequence", "Stripped.Sequence"]
    try:
        df = pd.read_parquet(report, columns=cols) if report.suffix == ".parquet" else \
            pd.read_csv(report, sep="\t", usecols=cols, dtype=str)
    except Exception:  # noqa: BLE001
        return []
    pairs = df.dropna().drop_duplicates()
    found = {}
    for ms in pairs["Modified.Sequence"].unique():
        for m in re.finditer(r"([A-Z]?)\(UniMod:(\d+)\)", ms):
            key = (m.group(2), m.group(1) or "N-term")
            found[key] = found.get(key, 0) + 1
    out = []
    for (uid, site), n in sorted(found.items()):
        fixed = None
        if len(site) == 1:       # fixed = every occurrence of the residue, in every peptide, carries this modification
            has = pairs[pairs["Stripped.Sequence"].str.contains(site, regex=False)]
            tag = f"{site}(UniMod:{uid})"
            fixed = bool(len(has)) and bool((has["Modified.Sequence"].str.count(re.escape(tag))
                                             == has["Stripped.Sequence"].str.count(site)).all())
        out.append({"unimod": uid, "site": site, "fixed": fixed, "peptides": n})
    return out


def make_standard(job, pid, ids, options):
    from . import convert
    p = load_project(pid)
    reports = _targets(p, ids, lambda f: f["type"] == "SEARCH" and f["engine"] == "DIA-NN" and "main report" in f["role"])
    if not reports:
        raise UserFacingError("Add the DIA-NN main report (report.tsv or report.parquet) first.")
    fastas = package.included(p, "FASTA")
    if not fastas:
        raise UserFacingError("Add the FASTA database you searched: mzTab and mzIdentML list the protein for every "
                              "peptide, and the app takes it from there.")
    fasta = Path(options.get("fasta") or fastas[0]["path"])
    route = options.get("route") or p.get("choices", {}).get("result_route") or "mztab"
    report = Path(reports[0]["path"])
    package.assign_targets(p)
    raws = package.included(p, "RAW")
    stem = lambda f: re.sub(r"\.(mzml|mzml\.gz|raw)$", "", Path(f["path"]).name, flags=re.I)  # noqa: E731
    # any mzML can be used to find the spectra, whether it is a peak list or the run itself submitted as RAW
    mzmls = {stem(f): f for f in p["files"] if f["type"] in ("PEAK", "RAW") and f["path"].lower().endswith((".mzml", ".mzml.gz"))}
    # DIA-NN's MS2.Scan is a position among MS2 spectra, not a scan number: only the run's mzML can turn it into the
    # right spectrum. Thermo raw files without an mzML are converted first.
    todo = [f for f in raws if f["engine"] == "Thermo" and f["name"].lower().endswith(".raw") and stem(f) not in mzmls]
    share = 0.75 if todo else 0.0
    for k, f in enumerate(todo):
        lo, hi = share * k / len(todo), share * (k + 1) / len(todo)

        class Sub:
            def progress(self, x, m=""):
                job.progress(lo + (hi - lo) * x, f"Making mzML of {f['name']} (needed to find each spectrum): {m}")

            def check(self):
                job.check()

            def cancelled(self):
                return job.cancelled()
        out = convert.raw_to_mzml(f["path"], _gen_dir(pid), job=Sub())
        p = load_project(pid)
        g = _add_generated(p, Path(out), "PEAK", f"mzML peak list made from {f['name']}", {"from_raw": f["id"]})
        g["include"] = route == "mzid"          # an mzTab submission does not need the peak lists uploaded
        save_project(p)
        mzmls[stem(f)] = g
    p = load_project(pid)
    peaks = {k: f["path"] for k, f in mzmls.items()}
    raw_paths = {stem(f): f["path"] for f in package.included(p, "RAW")}
    names = {Path(f["path"]).name: f["target"] for f in package.included(p) if f.get("target")}
    sp = (p["metadata"].get("species") or [None])[0]
    settings = {**(options.get("settings") or {}), "location_names": names,
                **({"reference": "raw"} if route == "mztab" else {}),
                **({"species": {"accession": sp["accession"], "name": sp["name"]}} if sp else {})}
    prefix = re.sub(r"\.(tsv|parquet)$", "", report.name)
    prefix = package.detect.clean_name(prefix) if prefix != "report" else package.detect.clean_name(p["name"] or "DIANN")

    class Conv:
        def progress(self, x, m=""):
            job.progress(share + (1 - share) * x, m)

        def check(self):
            job.check()

        def cancelled(self):
            return job.cancelled()
    job.progress(share + 0.01, "Reading the DIA-NN report")
    res = convert.diann_to_standard(report, [f["path"] for f in fastas] if len(fastas) > 1 else fasta, _gen_dir(pid), prefix,
                                    peak_files=peaks or None, raw_files=raw_paths or None, settings=settings, job=Conv(),
                                    formats=("mzid", "mztab") if route == "mzid" else ("mztab", "mzid"))
    mods = _report_mods(report)
    p = load_project(pid)
    info = {k: v for k, v in res.items() if k not in ("mzid", "mztab", "validation")}
    info["validation"] = res.get("validation")
    info["modifications"] = mods
    info["source"] = report.name
    made = []
    val = res.get("validation") or {}
    if res.get("mztab"):
        g = _add_generated(p, Path(res["mztab"]), "RESULT" if route == "mztab" else "OTHER", f"mzTab made from {report.name}", info)
        g["validation"] = val.get("mztab")
        made.append(g)
    if res.get("mzid"):
        g = _add_generated(p, Path(res["mzid"]), "RESULT" if route == "mzid" else "OTHER", f"mzIdentML made from {report.name}", info)
        g["validation"] = val.get("mzid")
        made.append(g)
    rep = package.file_by_id(p, reports[0]["id"])
    rep["info"] = {**(rep.get("info") or {}), "modifications": mods}
    p.setdefault("choices", {})["result_route"] = route
    package.assign_targets(p)
    save_project(p)
    return {"made": [f["name"] for f in made], "n_psms": res.get("n_psms"), "warnings": res.get("warnings", [])}


# ---------------------------------------------------------------- raw -> mzML
def make_mzml(job, pid, ids, options):
    from . import convert
    p = load_project(pid)
    raws = _targets(p, ids, lambda f: f["type"] == "RAW" and f["engine"] == "Thermo" and f["name"].lower().endswith(".raw"))
    if not raws:
        raise UserFacingError("mzML can be made here from Thermo .raw files only. For other vendors, export mzML from "
                              "the instrument software or ProteoWizard msconvert.")
    made = []
    for k, f in enumerate(raws):
        lo, hi = k / len(raws), (k + 1) / len(raws)

        class Sub:            # scale the converter's 0..1 progress into this file's share
            def progress(self, x, m=""):
                job.progress(lo + (hi - lo) * x, f"{f['name']}: {m}" if m else "")

            def check(self):
                job.check()

            def cancelled(self):
                return job.cancelled()
        out = convert.raw_to_mzml(f["path"], _gen_dir(pid), job=Sub())
        p = load_project(pid)
        g = _add_generated(p, Path(out), "PEAK", f"mzML peak list made from {f['name']}", {"from_raw": f["id"]})
        save_project(p)
        made.append(g["name"])
    p = load_project(pid)
    package.assign_targets(p)
    save_project(p)
    return {"made": made}


# ---------------------------------------------------------------- validation
def validate(job, pid, ids, options):
    from . import convert
    p = load_project(pid)
    todo = _targets(p, ids, lambda f: f["type"] in ("RESULT", "PEAK", "FASTA") and not f.get("is_dir"))
    peaks = [f["path"] for f in package.included(p, "PEAK")]
    out = {}
    for k, f in enumerate(todo):
        lo, hi = k / max(len(todo), 1), (k + 1) / max(len(todo), 1)

        class Sub:
            def progress(self, x, m=""):
                job.progress(lo + (hi - lo) * x, f"{f['name']}: {m}" if m else f"Checking {f['name']}")

            def check(self):
                job.check()

            def cancelled(self):
                return job.cancelled()
        job.progress(lo, f"Checking {f['name']}")
        low = f["name"].lower()
        try:
            if f["type"] == "FASTA":
                v = convert.validate_fasta(f["path"])
            elif low.endswith((".mztab", ".mztab.gz")):
                v = convert.validate_mztab(f["path"])
            elif f["type"] == "RESULT":
                v = convert.validate_mzid(f["path"], peak_files=peaks or None, job=Sub())
            elif low.endswith((".mzml", ".mzml.gz")):
                v = convert.validate_mzml(f["path"], quick=bool(options.get("quick", True)), job=Sub())
            else:
                continue
        except UserFacingError:
            raise
        except Exception as e:  # noqa: BLE001
            v = {"ok": False, "errors": [f"{type(e).__name__}: {e}"]}
        p = load_project(pid)
        package.file_by_id(p, f["id"])["validation"] = v
        save_project(p)
        out[f["name"]] = v.get("ok")
    return {"checked": out}


# ---------------------------------------------------------------- build
def build(job, pid, ids, options):
    p = load_project(pid)
    out_dir = options.get("out_dir") or p.get("out_dir")
    if not out_dir:
        raise UserFacingError("Choose where to build the package.")
    return package.build(job, p, out_dir, mode=options.get("mode") or p.get("choices", {}).get("link_mode") or "link")


ACTIONS = {"read_raw": read_raw, "make_standard": make_standard, "make_mzml": make_mzml, "validate": validate, "build": build}
