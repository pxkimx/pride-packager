"""A first draft of the data processing protocol, written only from facts found in the user's files.

Software name and version, settings, database and modifications are read from the search engine's own
log/settings files; anything the files cannot tell (normalisation, statistics) is left as a bracketed prompt
for the user. Nothing is invented: a missing fact is simply not mentioned.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

from . import package

TAIL = "[Please add anything else you did after the search, e.g. normalisation, filtering, statistics and software versions.]"


def _count_fasta(path: str) -> int | None:
    try:
        with open(path, "rb") as f:
            return sum(1 for line in f if line.startswith(b">"))
    except OSError:
        return None


def _diann(p: dict) -> list[str]:
    logs = [f for f in package.included(p) if f["engine"] == "DIA-NN" and "log" in f["role"].lower()]
    reports = [f for f in package.included(p) if f["engine"] == "DIA-NN" and "main report" in f["role"]]
    if not (logs or reports):
        return []
    out, version, settings = [], "", []
    if logs:
        txt = Path(logs[0]["path"]).read_text(errors="replace").splitlines()
        m = re.match(r"DIA-NN\s+([\d.]+\w*)", txt[0] if txt else "")
        version = m.group(1) if m else ""
        # DIA-NN prints each setting as an English sentence between the command line and "N files will be processed"
        start = next((i for i, l in enumerate(txt) if l.strip().startswith(("/", "diann", "DIA-NN.exe", "\"")) and "--" in l), None)
        if start is not None:
            for l in txt[start + 1:]:
                l = l.strip()
                if re.match(r"^\d+ files? will be processed", l) or l.startswith("["):
                    break
                if l and not l.startswith(("Thread number", "Logical CPU", "Compiled")) and len(l) < 260:
                    settings.append(l.rstrip(".") + ".")
    out.append(f"The data were analysed with DIA-NN{(' ' + version) if version else ''} (Demichev et al., Nat Methods 2020).")
    if settings:
        keep = [s for s in settings if not re.search(r"(heuristic|useful primarily|not supported in FASTA|matrices will be saved|"
                                                     r"spectral library will be generated|will be retained if deemed)", s, re.I)]
        out.append("Search settings (from the DIA-NN log): " + " ".join(keep[:24]))
    return out


def _maxquant(p: dict) -> list[str]:
    par = [f for f in package.included(p) if f["engine"] == "MaxQuant" and f["name"].lower() in ("parameters.txt", "mqpar.xml")]
    if not par:
        return []
    facts = {}
    for f in par:
        txt = Path(f["path"]).read_text(errors="replace")
        if f["name"].lower() == "parameters.txt":
            for line in txt.splitlines():
                k, _, v = line.partition("\t")
                if k in ("Version", "PSM FDR", "Protein FDR", "Fasta file", "Match between runs", "Fixed modifications"):
                    facts[k] = v.strip()
        else:
            m = re.search(r"<maxQuantVersion>([^<]+)<", txt)
            if m:
                facts.setdefault("Version", m.group(1))
            for tag, k in (("enzymes", "Enzymes"), ("fixedModifications", "Fixed modifications"), ("variableModifications", "Variable modifications")):
                vals = re.findall(rf"<{tag}>\s*((?:<string>[^<]*</string>\s*)+)</{tag}>", txt)
                if vals:
                    facts[k] = ", ".join(re.findall(r"<string>([^<]*)</string>", vals[0]))
    out = [f"The data were analysed with MaxQuant{(' ' + facts['Version']) if facts.get('Version') else ''} (Cox and Mann, Nat Biotechnol 2008)."]
    bits = [f"{k.lower()}: {v}" for k, v in facts.items() if k != "Version" and v]
    if bits:
        out.append("Settings (from the MaxQuant parameters): " + "; ".join(bits) + ".")
    return out


def _fragpipe(p: dict) -> list[str]:
    wf = [f for f in package.included(p) if f["engine"] == "FragPipe" and f["name"].lower().endswith(".workflow")]
    logs = [f for f in package.included(p) if f["engine"] == "FragPipe" and f["name"].lower().startswith("log_")]
    if not (wf or logs):
        return []
    version = ""
    if logs:
        m = re.search(r"FragPipe version ([\d.]+\w*)", Path(logs[0]["path"]).read_text(errors="replace")[:20000])
        version = m.group(1) if m else ""
    facts = {}
    if wf:
        for line in Path(wf[0]["path"]).read_text(errors="replace").splitlines():
            k, _, v = line.partition("=")
            if k in ("msfragger.search_enzyme_name_1", "msfragger.precursor_true_tolerance", "msfragger.fragment_mass_tolerance",
                     "msfragger.allowed_missed_cleavage_1", "phi-report.filter", "ionquant.mbr"):
                facts[k.split(".", 1)[1]] = v.strip()
    out = [f"The data were analysed with FragPipe{(' ' + version) if version else ''} (MSFragger; Kong et al., Nat Methods 2017)."]
    if facts:
        out.append("Settings (from the FragPipe workflow): " + "; ".join(f"{k}: {v}" for k, v in facts.items()) + ".")
    return out


def _sage(p: dict) -> list[str]:
    js = [f for f in package.included(p) if f["engine"] == "Sage" and f["name"].lower() == "results.json"]
    if not js:
        return []
    try:
        d = json.loads(Path(js[0]["path"]).read_text())
    except Exception:  # noqa: BLE001
        return ["The data were searched with Sage (Lazear, J Proteome Res 2023)."]
    db = d.get("database", {})
    enz = db.get("enzyme", {})
    out = [f"The data were searched with Sage {d.get('version', '')} (Lazear, J Proteome Res 2023).".replace("  ", " ")]
    bits = []
    if enz:
        bits.append(f"cleavage at {enz.get('cleave_at', '')}, up to {enz.get('missed_cleavages', '?')} missed cleavages")
    if db.get("static_mods"):
        bits.append("fixed modifications " + ", ".join(f"{k} {v:+.4f}" for k, v in db["static_mods"].items()))
    if db.get("variable_mods"):
        bits.append("variable modifications " + ", ".join(f"{k} {v}" for k, v in db["variable_mods"].items()))
    if d.get("precursor_tol"):
        bits.append(f"precursor tolerance {d['precursor_tol']}")
    if d.get("fragment_tol"):
        bits.append(f"fragment tolerance {d['fragment_tol']}")
    if bits:
        out.append("Settings (from results.json): " + "; ".join(bits) + ".")
    return out


def data_processing(p: dict) -> str:
    parts = []
    for fn in (_diann, _maxquant, _fragpipe, _sage):
        try:
            parts += fn(p)
        except OSError:
            continue
    if not parts and package.plan(p)["engines"]:
        parts.append(f"The data were analysed with {', '.join(package.plan(p)['engines'])} [add version and settings].")
    fastas, seen = [], set()
    for f in package.included(p, "FASTA"):
        if f["name"] not in seen:
            seen.add(f["name"])
            fastas.append(f)
    for f in fastas[:3]:
        n = _count_fasta(f["path"])
        parts.append(f"The protein sequence database was {f['name']}" + (f" ({n:,} sequences)." if n else "."))
    gen = [f for f in package.included(p) if f.get("origin") == "generated" and "made from" in f.get("role", "")]
    if gen:
        src = (gen[0].get("info") or {}).get("source") or "the search report"
        fmts = " and ".join(sorted({"mzTab" if "mzTab" in f["role"] else "mzIdentML" for f in gen}))
        parts.append(f"For deposition, the identifications in {src} were converted to {fmts} with PRIDE Packager "
                     "(psims); each identification references the MS/MS scan reported by the search software.")
    peaks = [f for f in package.included(p, "PEAK") if f.get("origin") == "generated"]
    if peaks:
        parts.append("Peak lists (mzML) were generated from the raw files with ThermoRawFileParser (Hulstaert et al., "
                     "J Proteome Res 2020) using vendor peak picking.")
    parts.append(TAIL)
    return " ".join(parts)
