"""What is this file? PRIDE file type, its role in plain words, and which software made it.

PRIDE file types (PX submission tool): RAW, PEAK, RESULT, SEARCH, QUANT, FASTA, SPECTRUM_LIBRARY,
EXPERIMENTAL_DESIGN (SDRF), OTHER. Detection is by name and, where names are ambiguous, by the first line
of a text file — never by reading a whole file (raw files are many GB).
"""
from __future__ import annotations

import re
from pathlib import Path

TYPES = ["RAW", "PEAK", "RESULT", "SEARCH", "QUANT", "FASTA", "SPECTRUM_LIBRARY", "EXPERIMENTAL_DESIGN", "OTHER"]
TYPE_LABEL = {
    "RAW": "Raw instrument file", "PEAK": "Peak list (spectra)", "RESULT": "Standard result (mzIdentML / mzTab)",
    "SEARCH": "Search engine output", "QUANT": "Quantification table", "FASTA": "Protein database",
    "SPECTRUM_LIBRARY": "Spectral library", "EXPERIMENTAL_DESIGN": "Sample sheet (SDRF)", "OTHER": "Other file",
}
SKIP_NAMES = {".DS_Store", "Thumbs.db", "desktop.ini"}

# exact (lower-case) file names written by common search engines
ENGINE_FILES = {
    # MaxQuant txt/ folder
    "evidence.txt": ("MaxQuant", "SEARCH", "MaxQuant evidence table"),
    "msms.txt": ("MaxQuant", "SEARCH", "MaxQuant MS/MS identifications"),
    "msmsscans.txt": ("MaxQuant", "SEARCH", "MaxQuant MS/MS scans"),
    "peptides.txt": ("MaxQuant", "SEARCH", "MaxQuant peptides"),
    "proteingroups.txt": ("MaxQuant", "QUANT", "MaxQuant protein groups"),
    "modificationspecificpeptides.txt": ("MaxQuant", "SEARCH", "MaxQuant modification-specific peptides"),
    "parameters.txt": ("MaxQuant", "SEARCH", "MaxQuant parameters"),
    "summary.txt": ("MaxQuant", "SEARCH", "MaxQuant summary"),
    "allpeptides.txt": ("MaxQuant", "SEARCH", "MaxQuant all peptide features"),
    "mqpar.xml": ("MaxQuant", "SEARCH", "MaxQuant settings (mqpar.xml)"),
    # FragPipe / Philosopher
    "psm.tsv": ("FragPipe", "SEARCH", "FragPipe PSM table"),
    "peptide.tsv": ("FragPipe", "SEARCH", "FragPipe peptide table"),
    "protein.tsv": ("FragPipe", "SEARCH", "FragPipe protein table"),
    "ion.tsv": ("FragPipe", "SEARCH", "FragPipe ion table"),
    "combined_protein.tsv": ("FragPipe", "QUANT", "FragPipe combined proteins"),
    "combined_peptide.tsv": ("FragPipe", "QUANT", "FragPipe combined peptides"),
    "combined_ion.tsv": ("FragPipe", "QUANT", "FragPipe combined ions"),
    "combined_modified_peptide.tsv": ("FragPipe", "QUANT", "FragPipe combined modified peptides"),
    "fragpipe.workflow": ("FragPipe", "SEARCH", "FragPipe workflow settings"),
    "fragpipe-files.fp-manifest": ("FragPipe", "SEARCH", "FragPipe file manifest"),
    "log_fragpipe.txt": ("FragPipe", "SEARCH", "FragPipe log"),
    # Sage
    "results.sage.tsv": ("Sage", "SEARCH", "Sage PSM table"),
    "results.sage.parquet": ("Sage", "SEARCH", "Sage PSM table"),
    "results.json": ("Sage", "SEARCH", "Sage settings and summary"),
    "lfq.tsv": ("Sage", "QUANT", "Sage label-free quantification"),
    "tmt.tsv": ("Sage", "QUANT", "Sage TMT quantification"),
}


def _first_line(p: Path, n: int = 4096) -> str:
    try:
        with open(p, "rb") as f:
            return f.read(n).decode("utf-8", "replace").split("\n", 1)[0]
    except OSError:
        return ""


def _head(p: Path, n: int = 4096) -> str:
    try:
        with open(p, "rb") as f:
            return f.read(n).decode("utf-8", "replace")
    except OSError:
        return ""


def classify(path: str | Path) -> dict:
    """{type, role, engine, needs_zip, is_dir, size, note} for one file or vendor folder."""
    p = Path(path)
    name = p.name
    low = name.lower()
    is_dir = p.is_dir()
    out = {"type": "OTHER", "role": "Other file", "engine": "", "needs_zip": False, "is_dir": is_dir, "note": ""}

    # ---- vendor folders: a .d (Bruker, Agilent) or Waters .raw is a directory and must be zipped for PRIDE
    if is_dir:
        if low.endswith(".d"):
            vendor = "Bruker timsTOF" if (p / "analysis.tdf").exists() else "Bruker" if (p / "analysis.baf").exists() \
                else "Agilent" if (p / "AcqData").exists() else "vendor"
            out.update(type="RAW", role=f"{vendor} raw data folder (.d)", engine=vendor, needs_zip=True,
                       note="PRIDE accepts files only, so this folder will be zipped into one .zip file.")
        elif low.endswith(".raw"):
            out.update(type="RAW", role="Waters raw data folder (.raw)", engine="Waters", needs_zip=True,
                       note="PRIDE accepts files only, so this folder will be zipped into one .zip file.")
        else:
            out.update(role="Folder", note="Folders are opened and their files added one by one.")
        return out

    # ---- raw files
    raw_ext = {".raw": ("Thermo", "Thermo raw file"), ".wiff": ("Sciex", "Sciex raw file (.wiff)"),
               ".wiff2": ("Sciex", "Sciex raw file (.wiff2)"), ".lcd": ("Shimadzu", "Shimadzu raw file (.lcd)"),
               ".baf": ("Bruker", "Bruker raw file (.baf)"), ".tdf": ("Bruker", "Bruker raw file (.tdf)"),
               ".yep": ("Bruker", "Bruker raw file"), ".fid": ("Bruker", "Bruker raw file")}
    if low.endswith(".wiff.scan"):
        out.update(type="RAW", role="Sciex raw companion file (.wiff.scan)", engine="Sciex",
                   note="Keep it next to its .wiff file: both are needed.")
        return out
    if low.endswith((".d.zip", ".raw.zip", ".d.tar", ".d.tar.gz")):
        out.update(type="RAW", role="Zipped vendor raw folder", engine="vendor")
        return out
    for ext, (vendor, role) in raw_ext.items():
        if low.endswith(ext):
            out.update(type="RAW", role=role, engine=vendor)
            return out

    # ---- peak lists
    for ext, role in ((".mzml", "Peak list (mzML)"), (".mzml.gz", "Peak list (mzML, gzipped)"), (".mzxml", "Peak list (mzXML)"),
                      (".mgf", "Peak list (MGF)"), (".mgf.gz", "Peak list (MGF, gzipped)"), (".ms2", "Peak list (MS2)"),
                      (".apl", "Peak list (MaxQuant .apl)"), (".mzdata", "Peak list (mzData)"), (".pkl", "Peak list (PKL)"),
                      (".dta", "Peak list (DTA)")):
        if low.endswith(ext):
            out.update(type="PEAK", role=role)
            return out

    # ---- standard results
    if low.endswith((".mzid", ".mzid.gz", ".mzidentml")):
        out.update(type="RESULT", role="mzIdentML identification file")
        return out
    if low.endswith((".mztab", ".mztab.gz")):
        out.update(type="RESULT", role="mzTab identification / quantification file")
        return out

    # ---- SDRF
    if low.startswith("sdrf") or low.endswith((".sdrf.tsv", "_sdrf.tsv", "-sdrf.tsv")) or low == "sdrf.tsv":
        out.update(type="EXPERIMENTAL_DESIGN", role="SDRF-Proteomics sample sheet")
        return out

    # ---- FASTA
    if low.endswith((".fasta", ".fa", ".faa", ".fas", ".fasta.gz", ".fa.gz")):
        out.update(type="FASTA", role="Protein sequence database (FASTA)")
        return out

    # ---- spectral libraries
    if low.endswith((".speclib", ".predicted.speclib", ".msp", ".sptxt", ".splib", ".blib", ".dlib", ".elib", ".kit")) \
            or re.search(r"(lib|library)[^/]*\.(tsv|parquet|csv)$", low):
        out.update(type="SPECTRUM_LIBRARY", role="Spectral library",
                   engine="DIA-NN" if "speclib" in low or "lib.parquet" in low else "")
        return out

    # ---- known search-engine files by exact name
    if low in ENGINE_FILES:
        eng, typ, role = ENGINE_FILES[low]
        out.update(type=typ, role=role, engine=eng)
        return out

    # ---- DIA-NN
    if re.search(r"\.(pr|pg|gg|unique_genes)_matrix\.(tsv|parquet)$", low) or low.endswith(("matrix.tsv",)):
        kind = {"pr": "precursor", "pg": "protein group", "gg": "gene"}.get(re.sub(r".*\.(pr|pg|gg)_matrix.*", r"\1", low), "")
        out.update(type="QUANT", role=f"DIA-NN {kind} matrix".replace("  ", " "), engine="DIA-NN")
        return out
    if low.endswith((".stats.tsv",)):
        out.update(type="SEARCH", role="DIA-NN run statistics", engine="DIA-NN")
        return out
    if low.endswith((".log.txt",)) and ("diann" in low or "report" in low or "DIA-NN" in _head(p, 2048)):
        out.update(type="SEARCH", role="DIA-NN log (settings and version)", engine="DIA-NN")
        return out
    if low.endswith((".tsv", ".parquet", ".csv", ".txt")):
        head = _first_line(p) if not low.endswith(".parquet") else ""
        cols = set(re.split(r"[\t,]", head))
        if low.endswith(".parquet") and ("report" in low):
            out.update(type="SEARCH", role="DIA-NN main report (parquet)", engine="DIA-NN")
            return out
        if {"Precursor.Id", "Modified.Sequence"} <= cols or ({"Run", "Precursor.Id"} <= cols):
            out.update(type="SEARCH", role="DIA-NN main report", engine="DIA-NN")
            return out
        if {"PEP.StrippedSequence"} & cols or {"EG.PrecursorId"} & cols or {"PG.ProteinGroups", "R.FileName"} <= cols:
            out.update(type="SEARCH", role="Spectronaut report", engine="Spectronaut")
            return out
        if {"Annotated Sequence", "Master Protein Accessions"} & cols:
            out.update(type="SEARCH", role="Proteome Discoverer export", engine="Proteome Discoverer")
            return out
        if {"peptide", "proteins", "spectrum_q", "hyperscore"} <= cols:
            out.update(type="SEARCH", role="Sage PSM table", engine="Sage")
            return out

    # ---- other engine formats by extension
    for ext, eng, role, typ in ((".pdresult", "Proteome Discoverer", "Proteome Discoverer result", "SEARCH"),
                                (".msf", "Proteome Discoverer", "Proteome Discoverer result (.msf)", "SEARCH"),
                                (".pepxml", "", "pepXML search result", "SEARCH"), (".pep.xml", "", "pepXML search result", "SEARCH"),
                                (".protxml", "", "protXML protein inference", "SEARCH"), (".prot.xml", "", "protXML protein inference", "SEARCH"),
                                (".idxml", "OpenMS", "OpenMS idXML", "SEARCH"), (".dat", "Mascot", "Mascot result (.dat)", "SEARCH"),
                                (".mzq", "", "mzQuantML", "QUANT"), (".sne", "Spectronaut", "Spectronaut experiment", "SEARCH"),
                                (".kojak.txt", "Kojak", "Kojak cross-link result", "SEARCH")):
        if low.endswith(ext):
            out.update(type=typ, role=role, engine=eng)
            return out
    if low.endswith((".py", ".r", ".sh", ".ipynb", ".json", ".yaml", ".yml", ".toml", ".md", ".pdf", ".docx", ".xlsx", ".txt", ".tsv", ".csv")):
        out.update(role={"py": "Script", "r": "Script", "sh": "Script", "ipynb": "Notebook", "pdf": "Document",
                         "docx": "Document", "md": "Document", "xlsx": "Spreadsheet"}.get(low.rsplit(".", 1)[-1], "Supporting file"))
    return out


def scan(paths: list[str], max_files: int = 5000) -> list[dict]:
    """Expand dropped files/folders into candidate submission files (vendor folders stay one item)."""
    found, seen = [], set()

    def add(p: Path):
        rp = str(p.resolve())
        if rp in seen or p.name in SKIP_NAMES or p.name.startswith("."):
            return
        seen.add(rp)
        c = classify(p)
        if p.is_dir() and c["type"] == "OTHER":
            for q in sorted(p.iterdir()):
                if len(found) >= max_files:
                    return
                add(q)
            return
        size = 0
        try:
            size = sum(f.stat().st_size for f in p.rglob("*") if f.is_file()) if p.is_dir() else p.stat().st_size
        except OSError:
            pass
        found.append({"path": rp, "name": p.name, "size": size, **c})

    for s in paths:
        p = Path(s).expanduser()
        if p.exists():
            add(p)
    return found


def engines(files: list[dict]) -> list[str]:
    return sorted({f.get("engine") for f in files if f.get("engine") and f["type"] in ("SEARCH", "QUANT", "SPECTRUM_LIBRARY")})


SAFE = re.compile(r"[^A-Za-z0-9._-]+")


def clean_name(name: str) -> str:
    """A PRIDE-safe file name: letters, digits, dot, underscore, hyphen; no leading dot."""
    stem_ext = name
    out = SAFE.sub("_", stem_ext).strip("_")
    out = re.sub(r"_+", "_", out)
    return out.lstrip(".") or "file"
