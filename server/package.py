"""The submission: which files go in, what is missing, the checklist, and building the folder.

A project lists files where they are on disk. `plan()` works out the submission type PRIDE will accept
(COMPLETE or PARTIAL), what is still missing and how the app can create it, and every check that would
make PRIDE's validator refuse the upload. `build()` lays the package out in one folder, writes
submission.px, checksum.txt, the SDRF sample sheet and a README.
"""
from __future__ import annotations

import hashlib
import os
import re
import shutil
import time
import uuid
from datetime import datetime
from pathlib import Path

from . import detect
from .common import HOME, UserFacingError, read_json, save_project, write_json

FOLDER = {"RAW": "raw", "PEAK": "peak", "RESULT": "result", "SEARCH": "search", "QUANT": "quant", "FASTA": "fasta",
          "SPECTRUM_LIBRARY": "spectrum_library", "EXPERIMENTAL_DESIGN": "experimental_design", "OTHER": "other"}
PX_TYPE = {"RAW": "raw", "PEAK": "peak", "RESULT": "result", "SEARCH": "search", "QUANT": "quant", "FASTA": "fasta",
           "SPECTRUM_LIBRARY": "spectrum_library", "EXPERIMENTAL_DESIGN": "experimental_design", "OTHER": "other"}
TEXT_LIMITS = {"project_title": (30, 500), "project_description": (50, 5000), "sample_processing_protocol": (50, 5000),
               "data_processing_protocol": (50, 5000)}
REQUIRED_TEXT = ["project_title", "project_description", "sample_processing_protocol", "data_processing_protocol",
                 "keywords", "submitter_name", "submitter_email", "submitter_affiliation", "submitter_pride_login",
                 "lab_head_name", "lab_head_email", "lab_head_affiliation"]
REQUIRED_CV = ["experiment_type", "species", "tissue", "instrument", "modification"]
LABEL = {
    "project_title": "Project title", "project_description": "Project description",
    "sample_processing_protocol": "Sample processing protocol", "data_processing_protocol": "Data processing protocol",
    "keywords": "Keywords", "experiment_type": "Experiment type", "species": "Species", "tissue": "Tissue",
    "cell_type": "Cell type", "disease": "Disease", "instrument": "Instrument", "modification": "Modifications",
    "quantification": "Quantification method", "submitter_name": "Your name", "submitter_email": "Your e-mail",
    "submitter_affiliation": "Your affiliation", "submitter_pride_login": "Your PRIDE login (e-mail)",
    "lab_head_name": "Lab head name", "lab_head_email": "Lab head e-mail", "lab_head_affiliation": "Lab head affiliation",
}


# ---------------------------------------------------------------- files
def _inode(path: str):
    try:
        st = os.stat(path)
        return f"{st.st_dev}:{st.st_ino}"
    except OSError:
        return None


def _fingerprint(path: str, size: int) -> str | None:
    """Same size + same first and last MB = the same file for our purposes (a full hash of a raw file takes minutes)."""
    try:
        with open(path, "rb") as f:
            h = hashlib.sha1(f.read(1 << 20))
            if size > 2 << 20:
                f.seek(-(1 << 20), 2)
                h.update(f.read(1 << 20))
        return f"{size}:{h.hexdigest()}"
    except OSError:
        return None


def add_files(p: dict, paths: list[str]) -> dict:
    """Add files/folders (expanded). Returns {added, duplicates, skipped}."""
    have_path = {f["path"] for f in p["files"]}
    have_ino = {f.get("inode"): f for f in p["files"] if f.get("inode")}
    single = len(paths) == 1 and Path(paths[0]).is_file()
    found = detect.scan(paths)
    p["files"] = [f for f in p["files"] if f["id"] != "sdrf"]          # never re-add the app's own SDRF
    added, dups = [], []
    many = len(found) > 40
    for c in found:
        if c["path"] in have_path:
            continue
        ino = _inode(c["path"]) if not c["is_dir"] else None
        if ino and ino in have_ino:                     # the same file under another name (e.g. a hard link)
            dups.append({"name": c["name"], "same_as": have_ino[ino]["name"]})
            continue
        fp = _fingerprint(c["path"], c["size"]) if not c["is_dir"] else None
        twin = next((f for f in p["files"] if fp and f.get("fp") == fp), None)
        if twin:                                         # an identical copy in another folder
            dups.append({"name": c["name"], "same_as": twin["name"]})
            continue
        f = {"id": uuid.uuid4().hex[:8], "path": c["path"], "name": c["name"], "type": c["type"], "role": c["role"],
             "engine": c["engine"], "needs_zip": c["needs_zip"], "is_dir": c["is_dir"], "size": c["size"],
             "note": c["note"], "origin": "user", "inode": ino, "info": {}, "validation": None,
             # unrecognised files from a big folder (web reports, images) start unticked
             "include": not (c["type"] == "OTHER" and (many or not single) and len(found) > 1),
             "target": "", "fp": fp}
        p["files"].append(f)
        added.append(f["id"])
        if ino:
            have_ino[ino] = f
    assign_targets(p)
    save_project(p)
    return {"added": len(added), "duplicates": dups, "found": len(found)}


def assign_targets(p: dict) -> None:
    """Give every included file a PRIDE-safe, unique name (kept if the user already set one)."""
    used = set()
    for f in p["files"]:
        if not f.get("include"):
            continue
        base = f.get("target_user") or detect.clean_name(f["name"] + (".zip" if f.get("needs_zip") else ""))
        name, k = base, 2
        while name.lower() in used:
            stem, dot, ext = base.partition(".")
            name = f"{stem}_{k}{dot}{ext}"
            k += 1
        used.add(name.lower())
        f["target"] = name


def file_by_id(p: dict, fid: str) -> dict:
    for f in p["files"]:
        if f["id"] == fid:
            return f
    raise UserFacingError("That file is no longer in the project.")


def included(p: dict, *types) -> list[dict]:
    return [f for f in p["files"] if f.get("include") and (not types or f["type"] in types)]


# ---------------------------------------------------------------- plan: what PRIDE will accept, what is missing
def plan(p: dict) -> dict:
    raw = included(p, "RAW")
    peak = included(p, "PEAK")
    res = included(p, "RESULT")
    search = included(p, "SEARCH")
    quant = included(p, "QUANT")
    fasta = included(p, "FASTA")
    sdrf = [f for f in included(p, "EXPERIMENTAL_DESIGN") if f["id"] != "sdrf"]
    diann_reports = [f for f in search if f["engine"] == "DIA-NN" and "main report" in f["role"]]
    mztab = [f for f in res if f["name"].lower().endswith((".mztab", ".mztab.gz"))]
    mzid = [f for f in res if f not in mztab]
    thermo = [f for f in raw if f["engine"] == "Thermo" and f["name"].lower().endswith(".raw")]

    actions, checks = [], []

    def check(level, key, text, fix=None):
        checks.append({"level": level, "key": key, "text": text, "fix": fix})

    # ---- submission type
    complete_ready = bool(raw) and (bool(mztab) or (bool(mzid) and bool(peak)))
    can_make_complete = bool(raw) and bool(diann_reports) and not complete_ready
    if complete_ready:
        stype = "COMPLETE"
        why = ("Your identifications are in a standard format (" + ("mzTab" if mztab else "mzIdentML with peak lists")
               + "), so PRIDE can link every identification to its spectrum. Reviewers and readers can browse them in PRIDE.")
    elif raw and (search or res):
        stype = "PARTIAL"
        why = ("PRIDE will store your raw files and search output as they are. A COMPLETE submission also needs the "
               "identifications in a standard format (mzIdentML or mzTab).")
    else:
        stype = "NOT READY"
        why = "A submission needs the raw files and the processed results (search output)."

    if can_make_complete:
        actions.append({"id": "make_standard", "title": "Create mzTab and mzIdentML from the DIA-NN report",
                        "text": "Turns the DIA-NN main report into the standard formats PRIDE needs for a COMPLETE "
                                "submission, with every identification pointing at its exact MS/MS spectrum. "
                                + ("Each raw file is first converted to mzML to find those spectra (about 10 minutes "
                                   "for an 8 GB file). " if thermo and not peak else "") + "Then about a minute.",
                        "files": [f["id"] for f in diann_reports], "recommended": True})
    if mzid and not peak and thermo:
        actions.append({"id": "make_mzml", "title": "Create mzML peak lists from the raw files",
                        "text": "mzIdentML files point to spectra by their ID inside a peak list, so PRIDE needs the "
                                "peak lists too. ThermoRawFileParser converts each .raw file (about 1–3 min and about "
                                "the raw file's size on disk per file). Not needed if you submit mzTab instead.",
                        "files": [f["id"] for f in thermo], "recommended": not mztab})
    if raw and not all(f.get("info") for f in thermo):
        actions.append({"id": "read_raw", "title": "Read instrument details from the raw files",
                        "text": "Reads the instrument model, acquisition date, scan counts and whether the run is DDA or "
                                "DIA, and fills in the instrument field for you. A few seconds per file.",
                        "files": [f["id"] for f in thermo if not f.get("info")], "recommended": True})

    # ---- file checks
    if not raw:
        check("block", "raw", "No raw files yet. PRIDE requires the raw instrument files.", "add_files")
    else:
        check("ok", "raw", f"{len(raw)} raw file{'s' if len(raw) > 1 else ''}.")
    if not (search or res):
        check("block", "results", "No search results yet. Add the output of your search software (for example the "
                                  "DIA-NN report, the MaxQuant txt folder, FragPipe tables).", "add_files")
    else:
        check("ok", "results", f"Processed results: {len(res)} standard, {len(search)} search, {len(quant)} quantification file(s).")
    if not fasta:
        check("warn", "fasta", "No protein database (FASTA). Not required, but reviewers expect the exact database you "
                               "searched.", "add_files")
    if len(fasta) > 1:
        check("warn", "fasta", f"{len(fasta)} FASTA files are included ({', '.join(f['name'] for f in fasta)}). Keep only the "
                               "database(s) you actually searched; untick the others in Data.", "add_files")
    for f in res:
        inf = f.get("info") or {}
        if f.get("origin") == "generated" and inf.get("complete_ok") is False:
            check("block", "refs", f"{f['name']} points to spectra by retention time only, so PRIDE cannot link each "
                                   "identification to its spectrum. Create it again after the raw files have mzML peak "
                                   "lists (Results ▸ Create).", "results")
    if mztab and mzid:
        check("info", "both", "Both mzTab and mzIdentML are marked RESULT. That is allowed, but if they hold the same "
                              "identifications, PRIDE validates them twice — you can set one of them to OTHER in Data.")
    zips = [f for f in raw if f.get("needs_zip")]
    if zips:
        check("info", "zip", f"{len(zips)} vendor folder(s) will be zipped during Build (PRIDE takes files, not folders).")
    wiff = [f for f in raw if f["name"].lower().endswith(".wiff")]
    scans = {f["name"].lower()[:-5] for f in raw if f["name"].lower().endswith(".wiff.scan")}
    for f in wiff:
        if f["name"].lower() not in scans:
            check("warn", "wiff", f"{f['name']} has no matching .wiff.scan file; Sciex needs both.", "add_files")
    missing = [f for f in p["files"] if f.get("include") and f["origin"] == "user" and not Path(f["path"]).exists()]
    for f in missing:
        check("block", "missing", f"{f['name']} is no longer at {f['path']}.", "remove_file")
    names = {}
    for f in included(p):
        names.setdefault(f["target"].lower(), []).append(f["name"])
    renamed = [f for f in included(p) if f["target"] != f["name"] + (".zip" if f.get("needs_zip") else "")]
    if renamed:
        check("info", "names", f"{len(renamed)} file name(s) will be changed in the package to PRIDE-safe names "
                               "(letters, digits, . _ -). Your originals are not renamed.")
    for f in included(p):
        v = f.get("validation")
        if v and not v.get("ok"):
            check("block" if f["type"] in ("RESULT", "PEAK") else "warn", "valid",
                  f"{f['name']}: " + "; ".join((v.get("errors") or ["did not pass validation"])[:3]), "validate")
    if stype == "COMPLETE" and mzid and peak:
        unchecked = [f for f in mzid if not f.get("validation")]
        if unchecked:
            check("warn", "valid", "Check that the mzIdentML spectra are found in the peak lists (Check & Build ▸ "
                                   "Validate). PRIDE rejects a COMPLETE submission whose references are missing.", "validate")

    # ---- metadata
    md = p["metadata"]
    for k in REQUIRED_TEXT:
        v = (md.get(k) or "").strip()
        lim = TEXT_LIMITS.get(k)
        if not v:
            check("block", "meta:" + k, f"{LABEL[k]} is empty.", "describe")
        elif lim and not (lim[0] <= len(v) <= lim[1]):
            check("block", "meta:" + k, f"{LABEL[k]} must be {lim[0]}–{lim[1]} characters (now {len(v)}).", "describe")
        elif k.endswith("email") or k.endswith("login"):
            if not re.match(r"^[^@\s]+@[^@\s]+\.[^@\s]+$", v):
                check("block", "meta:" + k, f"{LABEL[k]} does not look like an e-mail address.", "describe")
    kw = [k.strip() for k in (md.get("keywords") or "").split(",") if k.strip()]
    if md.get("keywords") and len(kw) < 3:
        check("warn", "meta:keywords", "PRIDE asks for at least three keywords (comma separated).", "describe")
    for k in REQUIRED_CV:
        if not md.get(k):
            check("block", "meta:" + k, f"{LABEL[k]}: choose at least one term.", "describe")
    if not md.get("quantification") and quant:
        check("warn", "meta:quantification", "You have quantification tables; say which quantification method was used.", "describe")
    if not sdrf and not p.get("samples"):
        check("warn", "sdrf", "No sample sheet (SDRF). Optional for PRIDE, but it makes the data reusable; the Samples "
                              "step writes one for you.", "samples")

    blocking = [c for c in checks if c["level"] == "block"]
    return {"submission_type": stype, "why": why, "actions": actions, "checks": checks, "ready": not blocking,
            "counts": {t: (len(sdrf) if t == "EXPERIMENTAL_DESIGN" else len(included(p, t))) for t in detect.TYPES},
            "size": sum(f["size"] for f in included(p)),
            "engines": detect.engines(included(p)),
            "acquisition": p.get("acquisition") or _guess_acq(p)}


def _guess_acq(p: dict) -> str:
    for f in included(p, "RAW"):
        g = (f.get("info") or {}).get("acquisition_guess")
        if isinstance(g, dict):
            g = g.get("mode") or g.get("value")
        if g:
            return g
    if any(f["engine"] in ("DIA-NN", "Spectronaut") for f in included(p)):
        return "DIA"
    if any(f["engine"] in ("MaxQuant", "FragPipe", "Sage", "Proteome Discoverer") for f in included(p)):
        return "DDA"
    return ""


# ---------------------------------------------------------------- submission.px
def px_lines(p: dict, paths: dict[str, str]) -> list[str]:
    """ProteomeXchange submission summary (format 2.2.x). `paths` maps file id -> path in the package."""
    from . import vocab
    md = p["metadata"]
    pl = plan(p)
    out = []

    def mtd(k, v):
        v = re.sub(r"[\t\r\n]+", " ", str(v)).strip()
        if v:
            out.append(f"MTD\t{k}\t{v}")
    for k in ("submitter_name", "submitter_email", "submitter_affiliation", "submitter_pride_login",
              "lab_head_name", "lab_head_email", "lab_head_affiliation", "project_title", "project_description"):
        mtd(k, md.get(k, ""))
    for k in ("keywords", "sample_processing_protocol", "data_processing_protocol"):
        mtd(k, md.get(k, ""))
    mtd("submission_type", pl["submission_type"] if pl["submission_type"] in ("COMPLETE", "PARTIAL") else "PARTIAL")
    if pl["submission_type"] != "COMPLETE":
        eng = ", ".join(pl["engines"]) or "the search software listed in the data processing protocol"
        mtd("reason_for_partial", md.get("reason_for_partial") or
            f"The results were produced with {eng}, whose output is not in a standard format (mzIdentML/mzTab).")
    for k in ("experiment_type", "species", "tissue", "cell_type", "disease", "instrument", "modification", "quantification"):
        for t in md.get(k) or []:
            mtd(k, vocab.px_term(t))
    for k in ("pubmed_id", "doi", "other_omics_link"):
        for v in re.split(r"[,;\s]+", md.get(k) or ""):
            mtd(k, v)
    if md.get("reanalysis"):
        for v in re.split(r"[,;\s]+", md["reanalysis"]):
            mtd("reanalysis_px", v)
    out.append("")
    files = [f for f in included(p) if f["id"] in paths]
    order = sorted(files, key=lambda f: ["RESULT", "SEARCH", "RAW", "PEAK", "QUANT", "FASTA", "SPECTRUM_LIBRARY",
                                         "EXPERIMENTAL_DESIGN", "OTHER"].index(f["type"]))
    num = {f["id"]: i for i, f in enumerate(order, 1)}
    raw_peak = [num[f["id"]] for f in order if f["type"] in ("RAW", "PEAK")]
    raw_only = [num[f["id"]] for f in order if f["type"] == "RAW"]
    out.append("FMH\tfile_id\tfile_type\tfile_path\tfile_mapping")
    for f in order:
        if f["type"] == "RESULT":
            mapping = raw_peak
        elif f["type"] == "SEARCH" and pl["submission_type"] != "COMPLETE":
            mapping = raw_only
        else:
            mapping = []
        out.append(f"FME\t{num[f['id']]}\t{PX_TYPE[f['type']]}\t{paths[f['id']]}\t{','.join(map(str, mapping))}")
    results = [f for f in order if f["type"] == "RESULT"]
    if results:
        out.append("")
        out.append("SMH\tfile_id\tspecies\ttissue\tcell_type\tdisease\tmodification\tinstrument\tquantification\texperimental_factor")
        j = lambda k: ",".join(x for x in (vocab.px_term(t) for t in (md.get(k) or [])) if x)  # noqa: E731
        factor = (md.get("experimental_factor") or "").strip() or "not specified"
        for f in results:
            out.append("\t".join(["SME", str(num[f["id"]]), j("species"), j("tissue"), j("cell_type"), j("disease"),
                                  j("modification"), j("instrument"), j("quantification"), factor]))
    return out


# ---------------------------------------------------------------- SDRF
SDRF_COLS = ["source name", "characteristics[organism]", "characteristics[organism part]", "characteristics[cell type]",
             "characteristics[disease]", "characteristics[biological replicate]", "assay name", "technology type",
             "comment[label]", "comment[instrument]", "comment[cleavage agent details]", "comment[fraction identifier]",
             "comment[technical replicate]", "comment[data file]"]


def sdrf_rows(p: dict) -> list[list[str]]:
    """One row per raw file, from the Samples step (blank answers become 'not available', as the spec asks)."""
    from . import vocab
    md = p["metadata"]
    mods = [vocab.sdrf_value("modification", t) for t in md.get("modification") or []]
    header = SDRF_COLS[:-1] + ["comment[modification parameters]"] * len(mods) + ["comment[data file]", "factor value[" + (p.get("factor") or "condition") + "]"]
    rows = [header]
    by_file = {s.get("file"): s for s in p.get("samples") or []}
    inst = (md.get("instrument") or [None])[0]
    for i, f in enumerate(included(p, "RAW"), 1):
        s = by_file.get(f["id"], {})
        na = lambda v: (str(v).strip() if v not in (None, "") else "not available")  # noqa: E731
        first = lambda k, kind: vocab.sdrf_value(kind, md[k][0]) if md.get(k) else ""  # noqa: E731
        org = s.get("organism") or first("species", "organism")
        rows.append([na(s.get("source_name") or f"sample {i}"), na(org),
                     na(s.get("organism_part") or first("tissue", "tissue")),
                     na(s.get("cell_type") or first("cell_type", "cell_type")),
                     na(s.get("disease") or first("disease", "disease") or "normal"), na(s.get("biological_replicate") or 1),
                     f"run {i}", "proteomic profiling by mass spectrometry", na(s.get("label") or "label free sample"),
                     vocab.sdrf_value("instrument", inst) if inst else "not available",
                     na(s.get("cleavage_agent") or "NT=Trypsin;AC=MS:1001251"), na(s.get("fraction") or 1),
                     na(s.get("technical_replicate") or 1)] + mods + [f.get("target") or f["name"], na(s.get("factor"))])
    return rows


# ---------------------------------------------------------------- checksums (cached: raw files are many GB)
CACHE = HOME / "checksums.json"


def sha1(path: Path, job=None, done_before: int = 0, total: int = 0) -> str:
    st = path.stat()
    key = f"{path.resolve()}|{st.st_size}|{int(st.st_mtime)}"
    cache = read_json(CACHE, {}) or {}
    if key in cache:
        return cache[key]
    h = hashlib.sha1()
    n = 0
    with open(path, "rb") as fh:
        while chunk := fh.read(8 << 20):
            h.update(chunk)
            n += len(chunk)
            if job and total:
                job.progress(0.6 + 0.35 * (done_before + n) / total, f"Checksum {path.name} ({n / 1e9:.1f} GB)")
    d = h.hexdigest()
    cache = read_json(CACHE, {}) or {}
    cache[key] = d
    write_json(CACHE, cache)
    return d


# ---------------------------------------------------------------- build
def build(job, p: dict, out_dir: str, mode: str = "link") -> dict:
    """Lay out the package. mode: link (hard link where possible, else copy) | copy."""
    from . import convert
    pl = plan(p)
    if not pl["ready"]:
        raise UserFacingError("Some required items are still missing — see the checklist.")
    out = Path(out_dir).expanduser()
    out.mkdir(parents=True, exist_ok=True)
    # the SDRF the app wrote last time is written again (the samples may have changed, the folder may be new)
    p["files"] = [f for f in p["files"] if f["id"] != "sdrf"]
    assign_targets(p)
    files = included(p)
    total = sum(f["size"] for f in files) or 1
    done = 0
    placed: dict[str, str] = {}
    linked = copied = zipped = 0
    for f in files:
        job.check()
        dest_dir = out / FOLDER[f["type"]]
        dest_dir.mkdir(exist_ok=True)
        dest = dest_dir / f["target"]
        src = Path(f["path"])
        job.progress(0.6 * done / total, f"Placing {f['target']}")
        if dest.exists() and dest.resolve() == src.resolve():
            pass                                                   # a file already generated inside the package
        elif f.get("needs_zip"):
            if not dest.exists():
                convert.zip_folder(src, dest, job=None)
            zipped += 1
        else:
            if dest.exists():
                same = _inode(str(dest)) == _inode(str(src))
                if not same:
                    dest.unlink()
            if not dest.exists():
                if mode == "link":
                    try:
                        os.link(src, dest)
                        linked += 1
                    except OSError:                              # another disk, or a file system without hard links
                        _copy(src, dest, job, done, total)
                        copied += 1
                else:
                    _copy(src, dest, job, done, total)
                    copied += 1
            else:
                linked += 1
        placed[f["id"]] = str(dest)
        done += f["size"]

    # SDRF written by the app (unless the user supplied one)
    if p.get("samples") and not included(p, "EXPERIMENTAL_DESIGN"):
        rows = sdrf_rows(p)
        sd = out / FOLDER["EXPERIMENTAL_DESIGN"]
        sd.mkdir(exist_ok=True)
        name = detect.clean_name((p["name"] or "submission")) + ".sdrf.tsv"
        (sd / name).write_text("\n".join("\t".join(r) for r in rows) + "\n")
        sdrf_entry = {"id": "sdrf", "type": "EXPERIMENTAL_DESIGN", "target": name, "name": name, "include": True,
                      "size": (sd / name).stat().st_size, "origin": "generated", "path": str(sd / name), "role": "SDRF sample sheet"}
        p["files"] = [f for f in p["files"] if f["id"] != "sdrf"] + [sdrf_entry]
        placed["sdrf"] = str(sd / name)

    # submission.px with paths inside the package
    px = px_lines(p, placed)
    (out / "submission.px").write_text("\n".join(px) + "\n", encoding="utf-8")

    # checksum.txt over every file that will be uploaded (bare names; PRIDE's format)
    job.progress(0.6, "Computing SHA-1 checksums")
    lines = ["# SHA-1 checksums written by PRIDE Packager " + datetime.now().strftime("%Y-%m-%d %H:%M")]
    tot2 = sum(Path(v).stat().st_size for v in placed.values()) or 1
    d2 = 0
    for fid, path in placed.items():
        pp = Path(path)
        lines.append(f"{pp.name}\t{sha1(pp, job, d2, tot2)}")
        d2 += pp.stat().st_size
    (out / "checksum.txt").write_text("\n".join(lines) + "\n")

    job.progress(0.97, "Writing README")
    (out / "README.md").write_text(readme(p, pl, placed, out))
    p["build"] = {"folder": str(out), "time": time.time(), "files": len(placed), "linked": linked, "copied": copied,
                  "zipped": zipped, "submission_type": pl["submission_type"], "size": tot2}
    p["out_dir"] = str(out)
    save_project(p)
    return p["build"]


def _copy(src: Path, dest: Path, job, done: int, total: int):
    free = shutil.disk_usage(dest.parent).free
    if free < src.stat().st_size + (1 << 30):
        raise UserFacingError(f"Not enough free space on the disk of {dest.parent} to copy {src.name} "
                              f"({src.stat().st_size / 1e9:.1f} GB needed, {free / 1e9:.1f} GB free). Build the package on the "
                              "same disk as the data, so files are linked instead of copied.")
    tmp = dest.with_name(dest.name + ".part")
    n = 0
    with open(src, "rb") as fi, open(tmp, "wb") as fo:
        while chunk := fi.read(16 << 20):
            fo.write(chunk)
            n += len(chunk)
            job.progress(0.6 * (done + n) / total, f"Copying {src.name} ({n / 1e9:.1f} GB)")
    os.replace(tmp, dest)


def readme(p: dict, pl: dict, placed: dict, out: Path) -> str:
    md = p["metadata"]
    rows = []
    for f in included(p):
        if f["id"] in placed:
            rel = Path(placed[f["id"]]).relative_to(out)
            how = {"generated": "made by PRIDE Packager", "user": "your file"}.get(f.get("origin"), "")
            rows.append(f"| {rel.parent} | {rel.name} | {f['type']} | {f.get('role', '')} ({how}) |")
    gen = [f for f in included(p) if f.get("origin") == "generated"]
    notes = []
    for f in gen:
        for w in (f.get("info") or {}).get("warnings", [])[:5]:
            notes.append(f"- {f['target']}: {w}")
    return f"""# PRIDE submission package: {md.get('project_title') or p['name']}

Built {datetime.now().strftime('%Y-%m-%d %H:%M')} by PRIDE Packager for a ProteomeXchange **{pl['submission_type']}**
submission via PRIDE. Every file has a unique, PRIDE-safe name.

| Folder | File | PRIDE type | What it is |
|---|---|---|---|
""" + "\n".join(rows) + f"""

`submission.px` (ProteomeXchange summary file) lists every file with its type and the project description;
`checksum.txt` holds the SHA-1 of every file (PRIDE checks it after upload).

## How to submit

1. Open the PX Submission Tool (https://www.ebi.ac.uk/pride/markdownpage/submitdatapage → "Submission Tool"),
   log in with your PRIDE account ({md.get('submitter_pride_login') or 'your PRIDE login'}).
2. Choose the bulk / "submission.px" option and load `{out / 'submission.px'}` — the tool reads the files and
   metadata from it. Or enter the same information by hand: it is all in `submission.px`.
3. Upload (Aspera or FTP; for very large datasets PRIDE recommends Globus — then upload `checksum.txt` too).
4. The dataset stays private until you ask PRIDE to release it or the paper is published; reviewers get a login.

""" + ("## Notes on generated files\n\n" + "\n".join(notes) + "\n" if notes else "")
