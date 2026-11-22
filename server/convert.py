"""Make and check the files PRIDE needs: instrument facts from raw files, raw -> mzML, DIA-NN report -> mzIdentML 1.1
and mzTab 1.0, and streaming validators for mzML / mzIdentML / mzTab / FASTA (files can be many GB).

Long functions take ``job=None`` (a common.Job): they call ``job.progress(fraction, message)`` and ``job.check()``
(which raises common.Cancelled). Problems the user can fix are raised as common.UserFacingError.

DIA-NN notes (checked against a real 1.8.1 run with its mzML): ``MS2.Scan`` is the 0-based index of the spectrum
among the run's MS2 spectra, not the Thermo scan number, so a spectrum reference can only be written correctly when
the run's mzML is available (it is read once to map the index to the nativeID; the mapping is verified by checking
that every precursor m/z lies inside the isolation window of the chosen spectrum). Without the mzML the
identifications are referenced by retention time only and the mzIdentML cannot make a COMPLETE submission.
"""
from __future__ import annotations

import collections
import datetime as _dt
import gzip
import hashlib
import json
import math
import numbers
import os
import re
import shutil
import sqlite3
import statistics
import tempfile
import threading
import time
import zipfile
from pathlib import Path
from xml.sax.saxutils import escape as _xml_escape

from . import common
from .common import Cancelled, UserFacingError  # noqa: F401  (re-exported for callers)

XSD_DIR = Path(__file__).resolve().parent / "data" / "xsd"
MZML_NS = "http://psi.hupo.org/ms/mzml"
MZID_NS = {"1.1.0": "http://psidev.info/psi/pi/mzIdentML/1.1", "1.2.0": "http://psidev.info/psi/pi/mzIdentML/1.2"}
SMALL_FILE = 100 * 1024 * 1024          # below this an mzIdentML is parsed whole to list every schema error
QUICK_SHA_LIMIT = 512 * 1024 * 1024     # quick mzML check computes the SHA-1 only below this size

__all__ = ["raw_metadata", "raw_to_mzml", "diann_to_standard", "validate_mzml", "validate_mzid", "validate_mztab",
           "validate_fasta", "zip_folder"]


# ====================================================================================== small helpers
def _prog(job, fraction, message=""):
    if job is not None:
        job.progress(fraction, message)


def _check(job):
    if job is not None:
        job.check()


class _Sub:
    """Maps a sub-task's 0..1 progress into [a, b] of the parent job."""

    def __init__(self, job, a, b):
        self.job, self.a, self.b = job, a, b

    def progress(self, f, msg=""):
        if self.job is not None:
            self.job.progress(self.a + (self.b - self.a) * max(0.0, min(1.0, f)), msg)

    def check(self):
        _check(self.job)

    def cancelled(self):
        return bool(self.job is not None and self.job.cancelled())


def _open_bin(path):
    path = str(path)
    return gzip.open(path, "rb") if path.lower().endswith(".gz") else open(path, "rb")


def _gb(n):
    return f"{n / 1e9:.1f} GB" if n >= 1e9 else f"{n / 1e6:.0f} MB"


def _stem(name) -> str:
    """'mzml/Run-1.mzML' -> 'run-1' (folder, .gz and spectrum-file extensions removed, lower case)."""
    s = re.split(r"[\\/]", str(name).rstrip("/\\"))[-1]
    for _ in range(3):
        s2 = re.sub(r"\.(gz|zip|mzml|mzxml|mgf|raw|d|wiff|wiff2|dia|mzid|ms2)$", "", s, flags=re.I)
        if s2 == s:
            break
        s = s2
    return s.lower()


def _local(tag) -> str:
    return tag.rsplit("}", 1)[-1] if isinstance(tag, str) else ""


def _fmt(x) -> str:
    if isinstance(x, bool):
        return "true" if x else "false"
    if isinstance(x, numbers.Integral):
        return str(int(x))
    if isinstance(x, numbers.Real):
        x = float(x)
        return repr(x) if math.isfinite(x) else "NaN"
    return str(x)


def _attr(tag: str, name: str):
    m = re.search(rf'(?<![A-Za-z]){name}="([^"]*)"', tag)
    return _xml_unescape(m.group(1)) if m else None


def _site_tokens(spec) -> list[str]:
    """DIA-NN site spec ('STY', 'C', '*n', 'n') or a list -> ['S', 'T', 'Y'] / ['Prot-N-term'] / ['N-term']."""
    if isinstance(spec, (list, tuple, set)):
        toks = list(spec)
    else:
        names = {"*n": "Prot-N-term", "*c": "Prot-C-term", "n": "N-term", "c": "C-term"}
        toks = [names.get(m.group(0), m.group(0)) for m in re.finditer(r"\*n|\*c|n|c|[A-Z]", str(spec or ""))]
    out = []
    for t in toks:
        if t not in out:
            out.append(t)
    return sorted(out, key=lambda t: (len(t) > 1, t))


# ====================================================================================== controlled vocabularies
_cv_lock = threading.Lock()
_psims_cache: dict = {}
_INSTRUMENT_FALLBACK = {   # used only when psims' bundled psi-ms.obo cannot be read
    "orbitrap astral": ("MS:1003378", "Orbitrap Astral"), "orbitrap exploris 480": ("MS:1003028", "Orbitrap Exploris 480"),
    "orbitrap eclipse": ("MS:1003029", "Orbitrap Eclipse"), "orbitrap ascend": ("MS:1003356", "Orbitrap Ascend"),
    "q exactive": ("MS:1001911", "Q Exactive"), "q exactive hf": ("MS:1002523", "Q Exactive HF"),
    "q exactive hf-x": ("MS:1002877", "Q Exactive HF-X"), "q exactive plus": ("MS:1002634", "Q Exactive Plus"),
    "orbitrap fusion lumos": ("MS:1002732", "Orbitrap Fusion Lumos"), "orbitrap fusion": ("MS:1002416", "Orbitrap Fusion"),
    "ltq orbitrap elite": ("MS:1001910", "LTQ Orbitrap Elite"), "ltq orbitrap velos": ("MS:1001742", "LTQ Orbitrap Velos"),
}


def _close_vendored(fh) -> None:
    """psims hands its bundled files over as a GzipFile around a file it opened; closing the GzipFile leaves that
    file open (ResourceWarning), so close both."""
    for f in (fh, getattr(fh, "fileobj", None)):
        try:
            f is not None and f.close()
        except Exception:  # noqa: BLE001
            pass


def _psi_ms():
    """{'name': {acc: name}, 'by_name': {lower name: acc}, 'instruments': set(acc), 'version': str} from the
    PSI-MS ontology bundled with psims (offline)."""
    with _cv_lock:
        if _psims_cache:
            return _psims_cache
        names, by_name, parents, version = {}, {}, collections.defaultdict(list), ""
        try:
            from psims.controlled_vocabulary.vendor import _use_vendored_psims_obo
            fh = _use_vendored_psims_obo()
            try:
                raw = fh.read()
            finally:
                _close_vendored(fh)
            txt = raw.decode("utf-8", "replace") if isinstance(raw, bytes) else raw
            m = re.search(r"^data-version:\s*(\S+)", txt, re.M)
            version = m.group(1) if m else ""
            for block in txt.split("\n[Term]\n")[1:]:
                tid = re.search(r"^id: (\S+)", block, re.M)
                nm = re.search(r"^name: (.+)$", block, re.M)
                if not tid or not nm:
                    continue
                tid, nm = tid.group(1), nm.group(1).strip()
                names[tid] = nm
                by_name.setdefault(nm.lower(), tid)
                for p in re.findall(r"^is_a: (\S+)", block, re.M):
                    parents[tid].append(p)
        except Exception:  # noqa: BLE001 - fall back to a short built-in list
            pass
        children = collections.defaultdict(list)
        for c, ps in parents.items():
            for p in ps:
                children[p].append(c)
        inst, stack = set(), ["MS:1000031"]
        while stack:
            for c in children.get(stack.pop(), []):
                if c not in inst:
                    inst.add(c)
                    stack.append(c)
        _psims_cache.update(name=names, by_name=by_name, instruments=inst, version=version)
        return _psims_cache


def instrument_cv(model: str):
    """'Orbitrap Astral' -> {'accession': 'MS:1003378', 'name': 'Orbitrap Astral'} or None."""
    if not model:
        return None
    cv = _psi_ms()
    key = model.strip().lower()
    acc = cv["by_name"].get(key)
    if acc and (not cv["instruments"] or acc in cv["instruments"]):
        return {"accession": acc, "name": cv["name"].get(acc, model)}
    if key in _INSTRUMENT_FALLBACK:
        a, n = _INSTRUMENT_FALLBACK[key]
        return {"accession": a, "name": n}
    # "Thermo Scientific Orbitrap Astral", "Orbitrap Astral OA10425": try trimming words
    words = model.split()
    for i in range(len(words)):
        for j in range(len(words), i, -1):
            sub = " ".join(words[i:j]).lower()
            acc = cv["by_name"].get(sub)
            if acc and acc in cv["instruments"] and j - i >= 2:
                return {"accession": acc, "name": cv["name"][acc]}
    return None


# UniMod: id -> (PSI name, monoisotopic mass delta). Common DIA-NN modifications; others come from the UniMod tables
# bundled with psims (offline).
UNIMOD = {
    1: ("Acetyl", 42.010565), 2: ("Amidated", -0.984016), 3: ("Biotin", 226.077598), 4: ("Carbamidomethyl", 57.021464),
    5: ("Carbamyl", 43.005814), 6: ("Carboxymethyl", 58.005479), 7: ("Deamidated", 0.984016),
    17: ("NIPCAM", 99.068414), 21: ("Phospho", 79.966331), 24: ("Propionamide", 71.037114),
    26: ("Pyro-carbamidomethyl", 39.994915), 27: ("Glu->pyro-Glu", -18.010565), 28: ("Gln->pyro-Glu", -17.026549),
    34: ("Methyl", 14.01565), 35: ("Oxidation", 15.994915), 36: ("Dimethyl", 28.0313), 37: ("Trimethyl", 42.04695),
    39: ("Methylthio", 45.987721), 40: ("Sulfo", 79.956815), 121: ("GG", 114.042927), 188: ("Label:13C(6)", 6.020129),
    199: ("Dimethyl:2H(4)", 32.056407), 214: ("iTRAQ4plex", 144.102063), 259: ("Label:13C(6)15N(2)", 8.014199),
    267: ("Label:13C(6)15N(4)", 10.008269), 312: ("Cysteinyl", 119.004099), 345: ("Trioxidation", 47.984744),
    385: ("Ammonia-loss", -17.026549), 425: ("Dioxidation", 31.989829), 510: ("Dimethyl:2H(4)13C(2)", 34.063117),
    730: ("iTRAQ8plex", 304.20536), 737: ("TMT6plex", 229.162932), 739: ("TMT", 224.152478),
    2016: ("TMTpro", 304.207146),
}
_unimod_extra: dict = {}


def unimod(uid):
    """UniMod id -> (name, mass) or None. Looks in the built-in table, then in psims' bundled unimod_tables.xml."""
    try:
        uid = int(uid)
    except (TypeError, ValueError):
        return None
    if uid in UNIMOD:
        return UNIMOD[uid]
    with _cv_lock:
        if not _unimod_extra:
            _unimod_extra[-1] = None
            try:
                from lxml import etree
                from psims.controlled_vocabulary.vendor import _use_vendored_unimod_xml
                fh = _use_vendored_unimod_xml()
                try:
                    for _, el in etree.iterparse(fh, events=("end",), tag="{*}modifications_row"):
                        try:
                            _unimod_extra[int(el.get("record_id"))] = (el.get("code_name"), float(el.get("mono_mass")))
                        except (TypeError, ValueError):
                            pass
                        el.clear()
                finally:
                    _close_vendored(fh)
            except Exception:  # noqa: BLE001
                pass
    return _unimod_extra.get(uid)


# ====================================================================================== acquisition guess
def _guess_acquisition(ms1, ms2, ms2_samples, method=""):
    """DIA or DDA from what the scans look like. ms2_samples: dicts with filter, target, width (any may be None)."""
    score, why = 0, []
    if method:
        base = re.split(r"[\\/]", method)[-1]
        if re.search(r"(?<![A-Za-z])(DIA|SWATH|diaPASEF|WiSIM|MSE)(?![a-z])", base, re.I):
            score += 2
            why.append(f"the acquisition method name ({base}) says DIA")
        elif re.search(r"(?<![A-Za-z])(DDA|ddaPASEF|TopN|Top\d+)(?![a-z])", base, re.I):
            score -= 2
            why.append(f"the acquisition method name ({base}) says DDA")
    filters = [s.get("filter") for s in ms2_samples if s.get("filter")]
    if filters:
        dd = sum(1 for f in filters if re.search(r"\s[dD]\s", f.split(" ms2 ")[0] + " ")) / len(filters)
        if dd >= 0.5:
            score -= 3
            why.append(f"{dd:.0%} of MS2 scan filters carry the data-dependent flag 'd'")
        elif dd == 0:
            score += 1
            why.append("no MS2 scan filter carries the data-dependent flag 'd'")
    targets = [round(s["target"], 2) for s in ms2_samples if s.get("target") is not None]
    if len(targets) >= 50:
        c = collections.Counter(targets)
        rep = sum(n for n in c.values() if n >= 2) / len(targets)
        if rep >= 0.6:
            score += 2
            why.append(f"the same isolation windows repeat cycle after cycle ({len(c)} distinct windows in "
                       f"{len(targets)} sampled MS2 scans)")
        elif rep <= 0.2:
            score -= 2
            why.append("isolation targets change from scan to scan (picked precursors)")
    widths = [s["width"] for s in ms2_samples if s.get("width")]
    if widths:
        w = statistics.median(widths)
        if w >= 4:
            score += 1
            why.append(f"wide isolation windows (median {w:g} m/z)")
        else:
            why.append(f"isolation windows {w:g} m/z wide")
    if ms1 and ms2:
        r = ms2 / ms1
        if r >= 30:
            score += 1
            why.append(f"{r:.0f} MS2 scans per MS1 scan")
        elif r <= 25:
            why.append(f"{r:.0f} MS2 scans per MS1 scan")
    mode = "DIA" if score >= 2 else "DDA" if score <= -2 else "unknown"
    return {"mode": mode, "reason": "; ".join(why) or "not enough information", "score": score}


# ====================================================================================== raw metadata
def _empty_meta(path):
    p = Path(path)
    size = _path_size(p)
    return {"path": str(p), "name": p.name, "format": "", "supported": True, "size_bytes": size,
            "instrument_model": "", "instrument_serial": "", "instrument_cv": None, "acquisition_date": "",
            "ms1_count": None, "ms2_count": None, "n_spectra": None, "counts_estimated": False,
            "rt_range_min": None, "mz_range": None, "precursor_mz_range": None, "polarity": "", "fragmentation": "",
            "software_version": "", "acquisition_method": "", "native_id_format": "",
            "acquisition_guess": {"mode": "unknown", "reason": "not read", "score": 0}, "warnings": [], "note": ""}


def _path_size(p: Path) -> int:
    try:
        if p.is_dir():
            return sum(f.stat().st_size for f in p.rglob("*") if f.is_file())
        return p.stat().st_size
    except OSError:
        return 0


def raw_metadata(path, job=None) -> dict:
    """Instrument facts for a raw/peak file. Thermo .raw (ThermoRawFileParser) and mzML are read properly; Bruker .d
    (analysis.tdf), Waters .raw folders and SCIEX .wiff give what their files show, with supported=False."""
    p = Path(path)
    if not p.exists():
        raise UserFacingError(f"File not found: {p}")
    low = p.name.lower()
    if p.is_file() and low.endswith(".raw"):
        return _thermo_metadata(p, job)
    if low.endswith((".mzml", ".mzml.gz")):
        return _mzml_metadata(p, job)
    meta = _empty_meta(p)
    meta["supported"] = False
    if p.is_dir() and low.endswith(".d"):
        meta["format"] = "Bruker .d folder"
        _bruker_metadata(p, meta)
    elif p.is_dir() and low.endswith(".raw"):
        meta["format"] = "Waters .raw folder"
        _waters_metadata(p, meta)
    elif low.endswith((".wiff", ".wiff2")):
        meta["format"] = "SCIEX WIFF"
        scan = p.with_name(p.name + ".scan")
        meta["note"] = ("SCIEX .wiff files cannot be read here; fill in the instrument by hand. "
                        + ("The matching .wiff.scan file is next to it (upload both)." if scan.exists()
                           else "PRIDE also needs the matching .wiff.scan file, which was not found next to it."))
    else:
        meta["format"] = p.suffix.lstrip(".") or "unknown"
        meta["note"] = "This file type cannot be read for instrument details; fill them in by hand."
    return meta


def _parse_date(s):
    s = (s or "").strip()
    for f in ("%m/%d/%Y %H:%M:%S", "%m/%d/%Y %I:%M:%S %p", "%d/%m/%Y %H:%M:%S", "%Y-%m-%d %H:%M:%S",
              "%Y-%m-%dT%H:%M:%S"):
        try:
            return _dt.datetime.strptime(s, f).isoformat()
        except ValueError:
            pass
    return s


def _thermo_metadata(p: Path, job=None) -> dict:
    from . import tools
    meta = _empty_meta(p)
    meta["format"] = "Thermo RAW"
    meta["native_id_format"] = "Thermo nativeID format"
    exe = tools.thermorawfileparser(job)
    _prog(job, 0.05, f"Reading instrument details from {p.name}")
    with tempfile.TemporaryDirectory(prefix="pp_meta_") as td:
        js = Path(td) / "meta.json"
        code, out = common.run_proc([str(exe), "-i", str(p), "-o", td, "-f", "4", "-m", "0", "-c", str(js)], job=job)
        if code != 0 or not js.exists():
            raise UserFacingError(f"ThermoRawFileParser could not read {p.name} (exit {code}). Is it a complete Thermo "
                                  f"raw file? Last output:\n{out[-800:]}")
        d = json.loads(js.read_text(errors="replace"))

        def grab(section):
            return {(x.get("name") or ""): (x.get("value") or "") for x in d.get(section, [])}, d.get(section, [])
        fp, _ = grab("FileProperties")
        ip, _ = grab("InstrumentProperties")
        md, _ = grab("MsData")
        ss, ss_list = grab("ScanSettings")
        sd, _ = grab("SampleData")
        meta["instrument_model"] = ip.get("Thermo Scientific instrument model", "") or ip.get("instrument model", "")
        meta["instrument_serial"] = ip.get("instrument serial number", "")
        meta["software_version"] = ip.get("Software Version", "")
        meta["acquisition_date"] = _parse_date(fp.get("Content Creation Date", ""))
        meta["instrument_cv"] = instrument_cv(meta["instrument_model"])
        meta["acquisition_method"] = re.split(r"[\\/]", sd.get("device acquisition method", ""))[-1]

        def num(v, cast=float):
            try:
                return cast(v)
            except (TypeError, ValueError):
                return None
        meta["ms1_count"] = num(md.get("Number of MS1 spectra"), int)
        meta["ms2_count"] = num(md.get("Number of MS2 spectra"), int)
        meta["n_spectra"] = num(ss.get("Number of scans"), int)
        lo, hi = num(md.get("MS min RT")), num(md.get("MS max RT"))
        if lo is not None and hi is not None:
            meta["rt_range_min"] = [lo, hi]
        mzr = ss.get("Mz range", "")
        if ":" in mzr:
            a, b = (num(x) for x in mzr.split(":", 1))
            meta["mz_range"] = [a, b]
        a, b = num(md.get("MS min MZ")), num(md.get("MS max MZ"))
        if a is not None and b is not None:
            meta["precursor_mz_range"] = [a, b]
        frag = [f"{x.get('value')} ({x.get('name')})" if x.get("value") else x.get("name")
                for x in ss_list if "dissociation" in (x.get("name") or "")]
        meta["fragmentation"] = ", ".join(frag)
        _check(job)
        # a sample of scans from the middle of the run: filter strings and isolation windows
        samples, pol = [], collections.Counter()
        n = meta["n_spectra"] or 0
        if n:
            first = max(1, n // 2)
            last = min(n, first + 799)
            q = Path(td) / "q.json"
            _prog(job, 0.5, "Sampling scans to tell DIA from DDA")
            code, out = common.run_proc([str(exe), "query", "-i", str(p), "-n", f"{first}-{last}", "-b", str(q)],
                                        job=job)
            if code == 0 and q.exists():
                try:
                    for s in json.loads(q.read_text(errors="replace")):
                        a = {x.get("name"): x.get("value") for x in s.get("attributes", [])}
                        if a.get("scan polarity"):
                            pol[a["scan polarity"].replace(" scan", "")] += 1
                        if a.get("ms level") == "2":
                            samples.append(_sample(a.get("filter string"), a.get("isolation window target m/z"),
                                                   a.get("isolation window lower offset"),
                                                   a.get("isolation window upper offset")))
                except (ValueError, KeyError) as e:
                    meta["warnings"].append(f"scan sample unreadable: {e}")
            else:
                meta["warnings"].append("ThermoRawFileParser could not sample scans; DIA/DDA guess uses counts only")
        meta["polarity"] = pol.most_common(1)[0][0] if pol else ""
    meta["acquisition_guess"] = _guess_acquisition(meta["ms1_count"], meta["ms2_count"], samples,
                                                   meta["acquisition_method"])
    _prog(job, 1.0, "Instrument details read")
    return meta


def _sample(filt, target, lo, hi):
    def f(v):
        try:
            return float(v)
        except (TypeError, ValueError):
            return None
    t, a, b = f(target), f(lo), f(hi)
    return {"filter": filt, "target": t, "width": (a + b) if a is not None and b is not None else None}


def _bruker_metadata(p: Path, meta: dict):
    tdf = p / "analysis.tdf"
    if not tdf.exists():
        meta["note"] = ("Bruker .d folder without analysis.tdf (not timsTOF): instrument details cannot be read here. "
                        "PRIDE needs the folder zipped.")
        return
    try:
        con = sqlite3.connect(f"file:{tdf}?mode=ro&immutable=1", uri=True)
        try:
            gm = dict(con.execute("SELECT Key, Value FROM GlobalMetadata").fetchall())
            meta["instrument_model"] = gm.get("InstrumentName", "")
            meta["instrument_serial"] = gm.get("InstrumentSerialNumber", "")
            meta["acquisition_date"] = gm.get("AcquisitionDateTime", "")
            meta["software_version"] = " ".join(x for x in (gm.get("AcquisitionSoftware"),
                                                            gm.get("AcquisitionSoftwareVersion")) if x)
            try:
                meta["mz_range"] = [float(gm["MzAcqRangeLower"]), float(gm["MzAcqRangeUpper"])]
            except (KeyError, ValueError, TypeError):
                pass
            rows = con.execute("SELECT MsMsType, COUNT(*), MIN(Time), MAX(Time) FROM Frames GROUP BY MsMsType").fetchall()
            pol = con.execute("SELECT Polarity, COUNT(*) FROM Frames GROUP BY Polarity").fetchall()
        finally:
            con.close()
    except sqlite3.Error as e:
        meta["warnings"].append(f"analysis.tdf unreadable: {e}")
        return
    kinds = {r[0]: r[1] for r in rows}
    meta["ms1_count"] = kinds.get(0, 0)
    meta["ms2_count"] = sum(v for k, v in kinds.items() if k != 0)
    meta["n_spectra"] = sum(kinds.values())
    if rows:
        meta["rt_range_min"] = [min(r[2] for r in rows) / 60, max(r[3] for r in rows) / 60]
    if pol:
        meta["polarity"] = {"+": "positive", "-": "negative"}.get(max(pol, key=lambda r: r[1])[0], "")
    meta["instrument_cv"] = instrument_cv(meta["instrument_model"])
    meta["native_id_format"] = "Bruker TDF nativeID format"
    if kinds.get(9):
        meta["acquisition_guess"] = {"mode": "DIA", "reason": f"{kinds[9]} diaPASEF frames (MsMsType 9)", "score": 5}
    elif kinds.get(8):
        meta["acquisition_guess"] = {"mode": "DDA", "reason": f"{kinds[8]} ddaPASEF frames (MsMsType 8)", "score": -5}
    meta["note"] = "Read from analysis.tdf. PRIDE needs the .d folder zipped (no mzML needed)."


def _waters_metadata(p: Path, meta: dict):
    h = p / "_HEADER.TXT"
    if h.exists():
        txt = h.read_text(errors="replace")
        m = re.search(r"\$\$ Acquired Date:\s*(.*)", txt)
        if m:
            meta["acquisition_date"] = m.group(1).strip()
        m = re.search(r"\$\$ Instrument:\s*(.*)", txt)          # e.g. "XEVO-G2XSQTOF#YCA123"
        if m:
            model, _, serial = m.group(1).strip().partition("#")
            meta["instrument_model"], meta["instrument_serial"] = model.strip(), serial.strip()
    meta["native_id_format"] = "Waters nativeID format"
    meta["note"] = "Waters .raw folder: fill in the instrument model by hand. PRIDE needs the folder zipped."


# ---------------------------------------------------------------------------------------------- mzML header/tail
def _mzml_head(path, nbytes=262144) -> str:
    with _open_bin(path) as f:
        b = f.read(nbytes)
    s = b.decode("utf-8", "replace")
    i = s.find("<spectrum ")
    return s[:i] if i > 0 else s


def _mzml_header_info(path) -> dict:
    head = _mzml_head(path)
    cv = _psi_ms()
    info = {"instrument_model": "", "instrument_cv": None, "instrument_serial": "", "native_id_format": "",
            "software": [], "start_time": "", "declared_spectra": None, "source_files": [], "id": ""}
    m = re.search(r'<spectrumList[^>]*\bcount="(\d+)"', head)
    info["declared_spectra"] = int(m.group(1)) if m else None
    m = re.search(r'<run [^>]*\bstartTimeStamp="([^"]+)"', head)
    info["start_time"] = m.group(1) if m else ""
    m = re.search(r'<run [^>]*\bid="([^"]+)"', head)
    info["id"] = m.group(1) if m else ""
    for m in re.finditer(r"<cvParam\b[^>]*>", head):
        tag = m.group(0)
        acc, name, value = _attr(tag, "accession") or "", _attr(tag, "name") or "", _attr(tag, "value") or ""
        if acc in cv["instruments"] and not info["instrument_model"]:
            info["instrument_model"] = name
            info["instrument_cv"] = {"accession": acc, "name": name}
        elif acc == "MS:1000529" and not info["instrument_serial"]:
            info["instrument_serial"] = value
        elif name.endswith("nativeID format") and not info["native_id_format"]:
            info["native_id_format"] = name
    if not info["instrument_model"]:
        m = re.search(r'name="([^"]*)"[^>]*/>\s*<cvParam[^>]*name="instrument serial number"', head)
        if m:
            info["instrument_model"] = m.group(1)
            info["instrument_cv"] = instrument_cv(m.group(1))
    for sid, ver in re.findall(r'<software\s+id="([^"]+)"[^>]*?version="([^"]*)"', head):
        info["software"].append(f"{sid} {ver}".strip())
    for m in re.finditer(r'<sourceFile\b[^>]*>', head):
        nm = re.search(r'name="([^"]*)"', m.group(0))
        info["source_files"].append(nm.group(1) if nm else "")
    return info


def _mzml_tail(path) -> dict:
    """indexListOffset, fileChecksum and where the checksummed bytes end (for an indexed, uncompressed mzML)."""
    out = {"indexed": False, "index_offset": None, "checksum": None, "checksum_end": None, "size": None}
    if str(path).lower().endswith(".gz"):
        return out
    size = os.path.getsize(path)
    out["size"] = size
    with open(path, "rb") as f:
        f.seek(max(0, size - 4096))
        tail = f.read()
    m = re.search(rb"<indexListOffset>\s*(\d+)\s*</indexListOffset>", tail)
    if m:
        out["indexed"] = True
        out["index_offset"] = int(m.group(1))
    m = re.search(rb"<fileChecksum>\s*([0-9a-fA-F]+)\s*</fileChecksum>", tail)
    if m:
        out["checksum"] = m.group(1).decode().lower()
        out["checksum_end"] = size - len(tail) + tail.rindex(b"<fileChecksum>") + len(b"<fileChecksum>")
    return out


def _mzml_index(path, tail=None) -> list[tuple[str, int]]:
    """[(spectrum id, byte offset)] from an indexed mzML's spectrum index (fast: reads only the index)."""
    tail = tail or _mzml_tail(path)
    if not tail["indexed"]:
        return []
    with open(path, "rb") as f:
        f.seek(tail["index_offset"])
        idx = f.read()
    j = idx.find(b'<index name="chromatogram"')
    spec = idx[:j] if j >= 0 else idx
    return [(_xml_unescape(m.group(1).decode("utf-8", "replace")), int(m.group(2)))
            for m in re.finditer(rb'<offset\s+idRef="([^"]*)"\s*>\s*(\d+)\s*</offset>', spec)]


def _xml_unescape(s: str) -> str:
    if "&" not in s:
        return s
    return (s.replace("&lt;", "<").replace("&gt;", ">").replace("&quot;", '"').replace("&apos;", "'")
            .replace("&amp;", "&"))


def _spectrum_fields(el, groups=None) -> dict:
    """ms level, RT (minutes), isolation window, filter, polarity, activation of one <spectrum> element."""
    d = {"ms": None, "rt": None, "target": None, "lo": None, "hi": None, "filter": None, "polarity": None,
         "activation": [], "win_lo": None, "win_hi": None}
    params = []
    for c in el.iter():
        t = _local(c.tag)
        if t == "cvParam":
            params.append((c, c.getparent()))
        elif t == "referenceableParamGroupRef" and groups:
            for acc, name, value, unit in groups.get(c.get("ref"), []):
                if acc == "MS:1000511":
                    d["ms"] = int(value)
    for c, parent in params:
        a = c.get("accession")
        v = c.get("value")
        if a == "MS:1000511":
            d["ms"] = int(v)
        elif a == "MS:1000016":
            rt = float(v)
            if c.get("unitAccession") == "UO:0000010" or c.get("unitName") == "second":
                rt /= 60.0
            d["rt"] = rt
        elif a == "MS:1000827":
            d["target"] = float(v)
        elif a == "MS:1000828":
            d["lo"] = float(v)
        elif a == "MS:1000829":
            d["hi"] = float(v)
        elif a == "MS:1000744" and d["target"] is None:
            d["target"] = float(v)
        elif a == "MS:1000512":
            d["filter"] = v
        elif a == "MS:1000130":
            d["polarity"] = "positive"
        elif a == "MS:1000129":
            d["polarity"] = "negative"
        elif a == "MS:1000501":
            d["win_lo"] = float(v)
        elif a == "MS:1000500":
            d["win_hi"] = float(v)
        elif parent is not None and _local(parent.tag) == "activation" and not v:
            d["activation"].append(c.get("name"))
    return d


def _clear(el):
    el.clear()
    while el.getprevious() is not None:
        del el.getparent()[0]


def _mzml_metadata(p: Path, job=None, n_sample=1500) -> dict:
    from lxml import etree
    meta = _empty_meta(p)
    meta["format"] = "mzML"
    info = _mzml_header_info(p)
    meta.update(instrument_model=info["instrument_model"], instrument_cv=info["instrument_cv"],
                instrument_serial=info["instrument_serial"], native_id_format=info["native_id_format"],
                acquisition_date=info["start_time"], software_version="; ".join(info["software"]),
                n_spectra=info["declared_spectra"])
    _prog(job, 0.1, f"Reading the first {n_sample} spectra of {p.name}")
    levels, samples, pol, act, rts, wl, wh = collections.Counter(), [], collections.Counter(), collections.Counter(), [], [], []
    try:
        with _open_bin(p) as fh:
            for _, el in etree.iterparse(fh, events=("end",), tag=f"{{{MZML_NS}}}spectrum", huge_tree=True):
                d = _spectrum_fields(el)
                levels[d["ms"]] += 1
                if d["rt"] is not None:
                    rts.append(d["rt"])
                if d["polarity"]:
                    pol[d["polarity"]] += 1
                for a in d["activation"]:
                    act[a] += 1
                if d["win_lo"] is not None:
                    wl.append(d["win_lo"])
                    wh.append(d["win_hi"])
                if d["ms"] == 2:
                    w = (d["lo"] + d["hi"]) if d["lo"] is not None and d["hi"] is not None else None
                    samples.append({"filter": d["filter"], "target": d["target"], "width": w})
                _clear(el)
                if sum(levels.values()) >= n_sample:
                    break
    except etree.XMLSyntaxError as e:
        meta["warnings"].append(f"mzML could not be read past the start: {e}")
    total = sum(levels.values())
    if total and meta["n_spectra"]:
        if total >= meta["n_spectra"]:
            meta["ms1_count"], meta["ms2_count"] = levels.get(1, 0), levels.get(2, 0)
        else:
            f1 = levels.get(1, 0) / total
            meta["ms1_count"] = round(meta["n_spectra"] * f1)
            meta["ms2_count"] = meta["n_spectra"] - meta["ms1_count"]
            meta["counts_estimated"] = True
    if rts:
        last = _last_spectrum_rt(p)
        meta["rt_range_min"] = [min(rts), last if last is not None else max(rts)]
    if wl:
        meta["mz_range"] = [min(wl), max(wh)]
    meta["polarity"] = pol.most_common(1)[0][0] if pol else ""
    names = {"beam-type collision-induced dissociation": "HCD", "collision-induced dissociation": "CID",
             "electron transfer dissociation": "ETD", "electron capture dissociation": "ECD",
             "electron transfer/higher-energy collision dissociation": "EThcD"}
    meta["fragmentation"] = ", ".join(f"{names.get(a, a)} ({a})" if a in names else a for a, _ in act.most_common())
    meta["acquisition_guess"] = _guess_acquisition(meta["ms1_count"], meta["ms2_count"], samples)
    if meta["counts_estimated"]:
        meta["acquisition_guess"]["reason"] += f" (from the first {total} spectra)"
    _prog(job, 1.0, "mzML details read")
    return meta


def _last_spectrum_rt(p):
    try:
        idx = _mzml_index(p)
        if not idx:
            return None
        with open(p, "rb") as f:
            f.seek(idx[-1][1])
            b = f.read(20000).decode("utf-8", "replace")
        m = re.search(r'<cvParam[^>]*accession="MS:1000016"[^>]*>', b)
        if not m:
            return None
        v = float(re.search(r'value="([^"]+)"', m.group(0)).group(1))
        return v / 60 if 'UO:0000010' in m.group(0) else v
    except (OSError, ValueError, AttributeError):
        return None


# ====================================================================================== raw -> mzML
def raw_to_mzml(raw, out_dir, job=None, peak_picking=True) -> Path:
    """Indexed mzML (vendor peak picking) of a Thermo .raw file, written as out_dir/<raw stem>.mzML and checked."""
    from . import tools
    raw, out_dir = Path(raw), Path(out_dir)
    if not (raw.is_file() and raw.suffix.lower() == ".raw"):
        raise UserFacingError(f"{raw.name} is not a Thermo .raw file. Only Thermo raw files are converted here; "
                              "Bruker .d and Waters .raw folders go to PRIDE zipped, as they are.")
    out_dir.mkdir(parents=True, exist_ok=True)
    size = raw.stat().st_size
    free = shutil.disk_usage(out_dir).free
    if free < size * 1.1:
        raise UserFacingError(f"Not enough free disk space in {out_dir} to convert {raw.name}: about {_gb(size)} is "
                              f"needed and {_gb(free)} is free.")
    exe = tools.thermorawfileparser(job)
    final = out_dir / f"{raw.stem}.mzML"
    tmp = Path(tempfile.mkdtemp(prefix=".pp_mzml_", dir=out_dir))
    stop = threading.Event()
    state = {"msg": f"Converting {raw.name}"}

    def watch():                 # TRFP prints its percentages without newlines; follow the growing file instead
        expected = size * 0.9
        while not stop.wait(1.0):
            outs = list(tmp.glob("*.mzML"))
            if outs:
                try:
                    n = outs[0].stat().st_size
                except OSError:
                    continue
                try:
                    _prog(job, 0.02 + 0.9 * min(1.0, n / expected), f"{state['msg']}: {_gb(n)} written")
                except Cancelled:
                    return
    th = threading.Thread(target=watch, daemon=True)

    def on_line(line):
        m = re.search(r"Processing (\d+) MS scans", line)
        if m:
            state["msg"] = f"Converting {raw.name} ({int(m.group(1)):,} scans)"
    cmd = [str(exe), "-i", str(raw), "-o", str(tmp), "-f", "2"] + ([] if peak_picking else ["-p"])
    try:
        _prog(job, 0.01, state["msg"])
        th.start()
        code, out = common.run_proc(cmd, job=job, on_line=on_line)
        stop.set()
        outs = list(tmp.glob("*.mzML"))
        if code != 0 or not outs:
            raise UserFacingError(f"ThermoRawFileParser could not convert {raw.name} (exit {code}). "
                                  f"Last output:\n{out[-1000:]}")
        os.replace(outs[0], final)
    finally:
        stop.set()
        shutil.rmtree(tmp, ignore_errors=True)
    _prog(job, 0.95, "Checking the mzML")
    v = validate_mzml(final, quick=True)
    if not v["ok"]:
        raise UserFacingError(f"The converted file {final.name} did not pass the check: " + "; ".join(v["errors"]))
    _prog(job, 1.0, f"Wrote {final.name}")
    return final


# ====================================================================================== mzML scan table
def _mzml_scan_table(path, job=None) -> dict:
    """Every spectrum of an mzML in file order: id, ms level, RT (min), isolation window; streamed with lxml."""
    from lxml import etree
    path = Path(path)
    total = path.stat().st_size
    head = _mzml_header_info(path)
    groups = {}
    ids, ms, rt, lo, hi = [], [], [], [], []
    last = time.time()
    with _open_bin(path) as fh:
        raw = fh.fileobj if hasattr(fh, "fileobj") else fh
        for _, el in etree.iterparse(fh, events=("end",), tag=f"{{{MZML_NS}}}spectrum", huge_tree=True):
            d = _spectrum_fields(el, groups)
            ids.append(el.get("id"))
            ms.append(d["ms"] or 0)
            rt.append(d["rt"] if d["rt"] is not None else float("nan"))
            t = d["target"]
            if t is None:
                lo.append(float("nan"))
                hi.append(float("nan"))
            else:
                lo.append(t - (d["lo"] if d["lo"] is not None else 1.0))
                hi.append(t + (d["hi"] if d["hi"] is not None else 1.0))
            _clear(el)
            if time.time() - last > 0.5:
                last = time.time()
                try:
                    pos = raw.tell()
                except (OSError, AttributeError):
                    pos = 0
                _prog(job, min(0.99, pos / total), f"Reading spectra of {path.name}: {len(ids):,}")
    return {"path": str(path), "ids": ids, "ms": ms, "rt": rt, "lo": lo, "hi": hi,
            "native_id_format": head["native_id_format"], "software": head["software"]}


# ====================================================================================== DIA-NN report reading
PROTON = 1.007276466812
WATER = 18.0105646837
MONO = {"G": 57.021463735, "A": 71.037113805, "S": 87.032028435, "P": 97.052763875, "V": 99.068413945,
        "T": 101.047678505, "C": 103.009184505, "L": 113.084064015, "I": 113.084064015, "N": 114.042927470,
        "D": 115.026943065, "Q": 128.058577540, "K": 128.094963050, "E": 129.042593135, "M": 131.040484645,
        "H": 137.058911875, "F": 147.068413945, "R": 156.101111050, "Y": 163.063328575, "W": 186.079312980,
        "U": 150.953633405, "O": 237.147726925}

COLS = {  # our name: DIA-NN column names, first found wins (1.8.x tsv / 1.9.x parquet / 2.x parquet)
    "run": ["Run"], "file": ["File.Name"], "modseq": ["Modified.Sequence"], "seq": ["Stripped.Sequence"],
    "charge": ["Precursor.Charge"], "q": ["Q.Value"], "pep": ["PEP"], "gq": ["Global.Q.Value"],
    "pg_q": ["PG.Q.Value", "Protein.Q.Value"], "rt": ["RT"], "ms2scan": ["MS2.Scan"], "cscore": ["CScore"],
    "quantity": ["Precursor.Quantity"], "proteotypic": ["Proteotypic"], "protein_ids": ["Protein.Ids"],
    "protein_group": ["Protein.Group"], "precursor_id": ["Precursor.Id"], "precursor_mz": ["Precursor.Mz"],
    "decoy": ["Decoy"], "run_index": ["Run.Index"],
}
REQUIRED = ["modseq", "q", "rt"]
MOD_TOKEN = re.compile(r"\(([^()]*)\)|\[([^\[\]]*)\]")


def _report_columns(report: Path) -> list[str]:
    if report.suffix.lower() == ".parquet":
        import pyarrow.parquet as pq
        return list(pq.read_schema(report).names)
    with open(report, "r", errors="replace") as f:
        return f.readline().rstrip("\r\n").split("\t")


def _read_report(report: Path, fdr: float, job=None):
    """DataFrame with our column names (see COLS), filtered at run-level precursor q-value <= fdr, decoys removed."""
    import pandas as pd
    cols = _report_columns(report)
    have = {k: next((c for c in v if c in cols), None) for k, v in COLS.items()}
    if not have["protein_ids"] and "Protein.Group" in cols:
        have["protein_ids"] = "Protein.Group"
    if not have["protein_group"] and have["protein_ids"]:
        have["protein_group"] = have["protein_ids"]
    missing = [COLS[k][0] for k in REQUIRED if not have[k]]
    if not have["run"] and not have["file"]:
        missing.append("Run (or File.Name)")
    if not have["protein_ids"]:
        missing.append("Protein.Ids")
    if missing:
        raise UserFacingError(f"{report.name} does not look like a DIA-NN main report: the column(s) "
                              f"{', '.join(missing)} are missing. Use DIA-NN's report.tsv (1.8) or report.parquet "
                              "(1.9 / 2.x), not a matrix file.")
    use = sorted({c for c in have.values() if c})
    rename = {}
    for k, c in have.items():
        if c:
            rename.setdefault(c, []).append(k)
    if report.suffix.lower() == ".parquet":
        _prog(job, 0.02, f"Reading {report.name}")
        df = pd.read_parquet(report, columns=use, filters=[(have["q"], "<=", fdr)])
    else:
        parts, done, total = [], 0, report.stat().st_size or 1
        reader = pd.read_csv(report, sep="\t", usecols=use, chunksize=200_000, dtype={have["modseq"]: str},
                             keep_default_na=False, na_values=[""], low_memory=False)
        for chunk in reader:
            _check(job)
            chunk[have["q"]] = pd.to_numeric(chunk[have["q"]], errors="coerce")
            parts.append(chunk[chunk[have["q"]] <= fdr])
            done += len(chunk)
            _prog(job, 0.02 + 0.06 * min(1.0, done * 1200 / total), f"Reading {report.name}: {done:,} rows")
        df = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=use)
    out = pd.DataFrame(index=df.index)
    for c, ks in rename.items():
        for k in ks:
            out[k] = df[c]
    if "decoy" in out and len(out):
        out = out[pd.to_numeric(out["decoy"], errors="coerce").fillna(0) == 0]
    if "run" not in out:
        out["run"] = out["file"].map(lambda s: re.split(r"[\\/]", str(s))[-1].rsplit(".", 1)[0])
    if "file" not in out:
        out["file"] = out["run"]
    out = out.reset_index(drop=True)
    return out, cols


def _diann_version_from_columns(report: Path, cols) -> str:
    if report.suffix.lower() != ".parquet":
        return "1.8.x"
    if "Run.Index" in cols or "File.Name" not in cols:
        return "2.x"
    return "1.9.x"


def parse_modseq(modseq: str):
    """'(UniMod:1)AC(UniMod:4)K' -> ('ACK', [(pos, name, mass|None, residue, unimod id|None, label)]).
    pos is 1-based; 0 = N-terminus."""
    seq, mods, i = [], [], 0
    s = str(modseq).strip("_")
    while i < len(s):
        ch = s[i]
        if ch in "([":
            m = MOD_TOKEN.match(s, i)
            if not m:
                raise ValueError(f"unbalanced bracket in {modseq}")
            label = (m.group(1) if m.group(1) is not None else m.group(2)).strip()
            i = m.end()
            uid, name, mass = None, None, None
            mm = re.match(r"(?i)unimod:(\d+)$", label)
            if mm:
                uid = int(mm.group(1))
                u = unimod(uid)
                if u:
                    name, mass = u
            else:
                try:
                    mass = float(label)
                except ValueError:
                    pass
            pos = len(seq)
            mods.append((pos, name, mass, seq[-1] if seq else "N-term", uid, label))
        elif ch.isalpha():
            seq.append(ch.upper())
            i += 1
        else:
            i += 1
    return "".join(seq), mods


def _calc_mz(seq, mods, z):
    try:
        m = sum(MONO[a] for a in seq) + WATER
    except KeyError:
        return None
    for x in mods:
        if x[2] is None:
            return None
        m += x[2]
    return (m + z * PROTON) / z


# ---------------------------------------------------------------------------------------------- FASTA
def _read_fasta(path):
    """OrderedDict accession -> (description, sequence); accession = first word of the header line."""
    seqs, acc, desc, buf = collections.OrderedDict(), None, "", []
    with open(path, "r", errors="replace") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if acc is not None:
                    seqs.setdefault(acc, (desc, "".join(buf)))
                acc, _, desc = line[1:].strip().partition(" ")
                buf = []
            elif acc is not None:
                buf.append(line.strip())
    if acc is not None:
        seqs.setdefault(acc, (desc, "".join(buf)))
    return seqs


def _fasta_aliases(seqs):
    """DIA-NN reports UniProt entries as the accession (sp|P12345|NAME -> P12345)."""
    al = {}
    for acc in seqs:
        parts = acc.split("|")
        if len(parts) >= 3 and parts[0] in ("sp", "tr"):
            al.setdefault(parts[1], acc)
            al.setdefault(parts[2], acc)
        elif len(parts) >= 2:
            al.setdefault(parts[1], acc)
    return al


def _evidence(pep, prot):
    out, i = [], prot.find(pep)
    while i >= 0:
        e = i + len(pep)
        out.append((i + 1, e, prot[i - 1] if i > 0 else "-", prot[e] if e < len(prot) else "-"))
        i = prot.find(pep, i + 1)
    return out


# ---------------------------------------------------------------------------------------------- DIA-NN settings
DIANN_DEFAULTS = {"cut": "K*,R*", "missed_cleavages": 1, "min_len": 7, "max_len": 30, "min_charge": 1,
                  "max_charge": 4, "min_pr_mz": 300, "max_pr_mz": 1800, "min_fr_mz": 200, "max_fr_mz": 1800,
                  "fdr": 0.01}
ENZYMES = {  # DIA-NN --cut rule -> (PSI-MS accession, name, site regexp)
    "K*,R*": ("MS:1001313", "Trypsin/P", "(?<=[KR])"),
    "K*,R*,!*P": ("MS:1001251", "Trypsin", "(?<=[KR])(?!P)"),
    "K*": ("MS:1001310", "Lys-C/P", "(?<=K)"),
    "K*,!*P": ("MS:1001309", "Lys-C", "(?<=K)(?!P)"),
    "R*": ("MS:1001303", "Arg-C", "(?<=R)(?!P)"),
    "*D": ("MS:1001304", "Asp-N", "(?=[BD])"),
    "F*,W*,Y*,L*,!*P": ("MS:1001306", "Chymotrypsin", "(?<=[FYWL])(?!P)"),
}
ENZYME_NAMES = {v[1].lower(): k for k, v in ENZYMES.items()}


def _find_log(report: Path):
    cands = [report.with_name(report.stem + ".log.txt"), report.with_name(report.name + ".log.txt"),
             report.with_name("report.log.txt")]
    cands += sorted(report.parent.glob("*.log.txt")) + sorted(report.parent.glob("*diann*.log"))
    for c in cands:
        if c.exists() and c.is_file():
            try:
                if "DIA-NN" in c.read_text(errors="replace")[:2000]:
                    return c
            except OSError:
                pass
    return None


def _parse_log(text: str) -> dict:
    out = {"version": "", "flags": {}, "fixed_mods": [], "var_mods": [], "ms2_ppm": None, "ms1_ppm": None,
           "ms1_recommended": None, "library_free": None, "command": ""}
    m = re.search(r"DIA-NN\s+(\d+\.\d+(?:\.\d+)?)", text)
    out["version"] = m.group(1) if m else ""
    cmdline = next((ln for ln in text.splitlines() if " --" in ln and ("diann" in ln.lower() or "--f " in ln)), "")
    out["command"] = cmdline.strip()
    flags = collections.defaultdict(list)
    for tok in re.split(r"\s--", " " + cmdline)[1:]:
        k, _, v = tok.strip().partition(" ")
        flags[k].append(v.strip())
    out["flags"] = {k: (v if len(v) > 1 else v[0]) for k, v in flags.items()}

    def mod_spec(s):  # "UniMod:35,15.994915,M"
        p = [x.strip() for x in s.split(",")]
        uid = re.match(r"(?i)unimod:(\d+)", p[0])
        try:
            mass = float(p[1]) if len(p) > 1 else None
        except ValueError:
            mass = None
        return {"uid": int(uid.group(1)) if uid else None, "label": p[0], "mass": mass,
                "sites": p[2] if len(p) > 2 else ""}
    for key, dest in (("fixed-mod", "fixed_mods"), ("var-mod", "var_mods")):
        vals = flags.get(key, [])
        for v in vals:
            if v:
                out[dest].append(mod_spec(v))
    if "unimod4" in flags or "Cysteine carbamidomethylation enabled as a fixed modification" in text:
        out["fixed_mods"].append({"uid": 4, "label": "UniMod:4", "mass": 57.021464, "sites": "C"})
    for k in flags:
        mm = re.fullmatch(r"unimod(\d+)", k)
        if mm and mm.group(1) != "4":
            u = unimod(mm.group(1))
            out["var_mods"].append({"uid": int(mm.group(1)), "label": f"UniMod:{mm.group(1)}",
                                    "mass": u[1] if u else None, "sites": "M" if mm.group(1) == "35" else ""})
    if "ox" in flags and not any(v["uid"] == 35 for v in out["var_mods"]):
        out["var_mods"].append({"uid": 35, "label": "UniMod:35", "mass": 15.994915, "sites": "M"})
    for uid, mass, site, kind in re.findall(
            r"(UniMod:\d+) with mass delta ([\d.\-]+) at (\S+) will be considered as (variable|fixed)", text):
        dest = out["var_mods"] if kind == "variable" else out["fixed_mods"]
        u = int(uid.split(":")[1])
        if not any(x["uid"] == u for x in dest):
            dest.append({"uid": u, "label": uid, "mass": float(mass), "sites": site})
    m = re.findall(r"Optimised mass accuracy:\s*([\d.]+)\s*ppm", text)
    out["ms2_ppm_optimised"] = float(m[-1]) if m else None
    m = re.findall(r"Recommended MS1 mass accuracy setting:\s*([\d.]+)\s*ppm", text)
    out["ms1_recommended"] = float(m[-1]) if m else None
    out["library_free"] = ("Library-free search enabled" in text) or ("fasta-search" in flags)
    return out


def _settings(report: Path, report_mods, given: dict | None, warnings: list):
    """Search settings: given dict > DIA-NN log next to the report > DIA-NN defaults (each default is warned)."""
    given = dict(given or {})
    log_path = Path(given["log"]) if given.get("log") else _find_log(report)
    log = _parse_log(log_path.read_text(errors="replace")) if log_path and log_path.exists() else None
    fl = log["flags"] if log else {}
    s, assumed = {}, []

    def pick(key, flag, cast, label):
        if given.get(key) not in (None, ""):
            s[key] = cast(given[key])
        elif log and flag in fl and fl[flag] not in ("", None) and not isinstance(fl[flag], list):
            s[key] = cast(fl[flag])
        else:
            s[key] = DIANN_DEFAULTS[key]
            assumed.append(f"{label} {DIANN_DEFAULTS[key]}")
    pick("missed_cleavages", "missed-cleavages", int, "missed cleavages")
    pick("min_len", "min-pep-len", int, "min peptide length")
    pick("max_len", "max-pep-len", int, "max peptide length")
    pick("min_charge", "min-pr-charge", int, "min precursor charge")
    pick("max_charge", "max-pr-charge", int, "max precursor charge")
    pick("min_pr_mz", "min-pr-mz", float, "min precursor m/z")
    pick("max_pr_mz", "max-pr-mz", float, "max precursor m/z")
    pick("min_fr_mz", "min-fr-mz", float, "min fragment m/z")
    pick("max_fr_mz", "max-fr-mz", float, "max fragment m/z")
    pick("fdr", "qvalue", float, "precursor FDR (q-value)")
    # enzyme
    if given.get("enzyme"):
        e = str(given["enzyme"])
        s["cut"] = ENZYME_NAMES.get(e.lower(), e)
    elif log and isinstance(fl.get("cut"), str) and fl["cut"]:
        s["cut"] = fl["cut"]
    else:
        s["cut"] = DIANN_DEFAULTS["cut"]
        assumed.append("enzyme Trypsin/P (DIA-NN default cut rule K*,R*)")
    s["met_excision"] = bool(given.get("met_excision", ("met-excision" in fl) if log else False))
    # tolerances
    s["ms2_ppm"] = given.get("fragment_tolerance_ppm")
    s["ms1_ppm"] = given.get("precursor_tolerance_ppm")
    s["tolerance_note"] = ""
    if s["ms2_ppm"] is None and log:
        if isinstance(fl.get("mass-acc"), str) and fl["mass-acc"]:
            s["ms2_ppm"] = float(fl["mass-acc"])
        elif log.get("ms2_ppm_optimised"):
            s["ms2_ppm"] = log["ms2_ppm_optimised"]
            s["tolerance_note"] = "MS2 mass accuracy optimised automatically by DIA-NN"
    if s["ms1_ppm"] is None and log and isinstance(fl.get("mass-acc-ms1"), str) and fl["mass-acc-ms1"]:
        s["ms1_ppm"] = float(fl["mass-acc-ms1"])
    s["ms1_recommended"] = log.get("ms1_recommended") if log else None
    if s["ms2_ppm"] is None:
        assumed.append("mass tolerances unknown (DIA-NN optimises them per run; none written)")
    # modifications
    fixed = [m for m in (given.get("fixed_mods") or [])]
    var = [m for m in (given.get("variable_mods") or [])]
    def norm(m):                    # 35, "35", "UniMod:35" or a dict {uid, label, mass, sites}
        if isinstance(m, dict):
            return dict(m)
        uid = int(str(m).split(":")[-1])
        return {"uid": uid, "label": f"UniMod:{uid}", "mass": None, "sites": ""}
    fixed, var = [norm(m) for m in fixed], [norm(m) for m in var]
    if not given.get("fixed_mods") and log:
        fixed = list(log["fixed_mods"])
    if not given.get("variable_mods") and log:
        var = list(log["var_mods"])
    declared = {m["uid"] for m in fixed + var if m.get("uid") is not None}
    seen_sites = collections.defaultdict(set)
    for (uid, label), sites in report_mods.items():
        seen_sites[(uid, label)] |= sites
    if not log and not given.get("fixed_mods") and (4, "UniMod:4") in seen_sites:
        fixed.append({"uid": 4, "label": "UniMod:4", "mass": 57.021464, "sites": "C"})
        declared.add(4)
        assumed.append("carbamidomethyl (C) as a fixed modification (seen in the report)")
    for (uid, label), sites in seen_sites.items():
        if uid is None or uid not in declared:
            u = unimod(uid) if uid is not None else None
            var.append({"uid": uid, "label": label, "mass": u[1] if u else None, "sites": sorted(sites)})
            if log or given.get("variable_mods"):
                warnings.append(f"modification {label} is in the report but not in the declared search settings; "
                                "listed as variable")
            declared.add(uid)
    for m in fixed + var:
        u = unimod(m["uid"]) if m.get("uid") is not None else None
        m["name"] = u[0] if u else None
        if m.get("mass") is None and u:
            m["mass"] = u[1]
        m["sites"] = _site_tokens(m.get("sites") or sorted(seen_sites.get((m.get("uid"), m.get("label")), set())))
    s["fixed_mods"], s["var_mods"] = fixed, var
    s["max_var_mods"] = fl.get("var-mods") if log else None
    s["library_free"] = log.get("library_free") if log else given.get("library_free")
    s["log"] = str(log_path) if log else ""
    s["log_version"] = log["version"] if log else ""
    s["protein_inference"] = ("relaxed (--relaxed-prot-inf)" if "relaxed-prot-inf" in fl else
                              f"--pg-level {fl['pg-level']}" if isinstance(fl.get("pg-level"), str) else "")
    if assumed:
        src = "no DIA-NN log was found next to the report and no settings were given" if not log else \
            "not stated in the DIA-NN log"
        warnings.append(f"Search settings assumed ({src}): " + "; ".join(assumed))
    for k in ("species", "title", "description", "mztab_id", "mztab_mode", "diann_version"):
        s[k] = given.get(k)
    return s


# ====================================================================================== spectrum resolution
def _resolve_run(rows_idx, df, table, warnings, run):
    """Map each report row of one run to a spectrum of its mzML. Returns (list of spectrum index or -1, method)."""
    import numpy as np
    ms = np.asarray(table["ms"], dtype=np.int16)
    rt = np.asarray(table["rt"], dtype=float)
    lo = np.asarray(table["lo"], dtype=float)
    hi = np.asarray(table["hi"], dtype=float)
    ms2_pos = np.nonzero(ms == 2)[0]
    sub = df.loc[rows_idx]
    mz = sub["_mz_check"].to_numpy(dtype=float)
    rrt = sub["rt"].to_numpy(dtype=float)
    n = len(sub)

    def score(cand):
        ok = cand >= 0
        c = np.where(ok, cand, 0)
        good = ok & (ms[c] == 2) & (lo[c] <= mz + 1e-6) & (mz - 1e-6 <= hi[c]) & (np.abs(rt[c] - rrt) < 1.0)
        return good, good.mean() if n else 0.0
    best, method, good = None, "", None
    if "ms2scan" in sub and sub["ms2scan"].notna().any():
        k = sub["ms2scan"].fillna(-1).astype(float).astype(np.int64).to_numpy()
        tries = {}
        a = np.where((k >= 0) & (k < len(ms2_pos)), ms2_pos[np.clip(k, 0, max(len(ms2_pos) - 1, 0))], -1) \
            if len(ms2_pos) else np.full(n, -1)
        tries["MS2.Scan = index among the MS2 spectra"] = a
        scan_of = {}
        for i, sid in enumerate(table["ids"]):
            m = re.search(r"scan=(\d+)", sid or "")
            if m:
                scan_of[int(m.group(1))] = i
        if scan_of:
            tries["MS2.Scan = scan number"] = np.array([scan_of.get(int(x), -1) for x in k])
        tries["MS2.Scan = index among all spectra"] = np.where((k >= 0) & (k < len(ms)), k, -1)
        scored = {name: score(c) for name, c in tries.items()}
        name = max(scored, key=lambda nm: scored[nm][1])
        if scored[name][1] >= 0.9:
            best, method, good = tries[name].copy(), name, scored[name][0]
        else:
            warnings.append(f"run {run}: MS2.Scan does not match the mzML under any known meaning "
                            f"(best {scored[name][1]:.0%}); spectra matched by retention time and isolation window")
    if best is None:
        best, good, method = np.full(n, -1), np.zeros(n, bool), "nearest MS2 spectrum by RT inside the isolation window"
    # rows without a good match: nearest-RT MS2 spectrum whose isolation window contains the precursor m/z
    bad = np.nonzero(~good)[0]
    if len(bad) and len(ms2_pos):
        r2 = rt[ms2_pos]
        order = np.argsort(r2, kind="stable")
        r2s, pos_s = r2[order], ms2_pos[order]
        lo_s, hi_s = lo[pos_s], hi[pos_s]
        W = 4000
        fixed = 0
        for j in bad:
            i = int(np.searchsorted(r2s, rrt[j]))
            a0, b0 = max(0, i - W), min(len(r2s), i + W)
            inwin = (lo_s[a0:b0] <= mz[j] + 1e-6) & (mz[j] - 1e-6 <= hi_s[a0:b0])
            if inwin.any():
                cand = np.nonzero(inwin)[0]
                c = cand[np.argmin(np.abs(r2s[a0:b0][cand] - rrt[j]))]
                best[j] = pos_s[a0 + c]
                fixed += 1
            else:
                best[j] = -1
        if method.startswith("MS2.Scan") and fixed:
            warnings.append(f"run {run}: {len(bad)} identification(s) did not fit their MS2.Scan spectrum; "
                            f"{fixed} matched by retention time instead")
    nf = int((best < 0).sum())
    if nf:
        warnings.append(f"run {run}: {nf} identification(s) have no matching MS2 spectrum in the mzML "
                        "(referenced by retention time)")
    return best.tolist(), method


# ====================================================================================== mzIdentML writer
class _XW:
    """Tiny streaming XML writer (escaping, indentation). Fast and with no hidden namespace re-declarations."""

    def __init__(self, fh):
        self.fh, self.depth = fh, 0

    @staticmethod
    def _attrs(attrs):
        out = []
        for k, v in attrs.items():
            if v is None:
                continue
            if isinstance(v, bool):
                v = "true" if v else "false"
            out.append(f' {k}="{_xml_escape(_fmt(v), {chr(34): "&quot;", chr(10): "&#10;", chr(9): "&#9;"})}"')
        return "".join(out)

    def start(self, tag, **attrs):
        self.fh.write(f"{'  ' * self.depth}<{tag}{self._attrs(attrs)}>\n")
        self.depth += 1

    def end(self, tag):
        self.depth -= 1
        self.fh.write(f"{'  ' * self.depth}</{tag}>\n")

    def empty(self, tag, **attrs):
        self.fh.write(f"{'  ' * self.depth}<{tag}{self._attrs(attrs)}/>\n")

    def text(self, tag, text, **attrs):
        self.fh.write(f"{'  ' * self.depth}<{tag}{self._attrs(attrs)}>{_xml_escape(str(text))}</{tag}>\n")

    def cv(self, acc, name, value="", ref=None, unit=None):
        a = {"cvRef": ref or acc.split(":")[0].replace("MS", "PSI-MS"), "accession": acc, "name": name,
             "value": "" if value is None else value}
        if unit:
            ua, un = unit
            a.update(unitCvRef=ua.split(":")[0].replace("MS", "PSI-MS"), unitAccession=ua, unitName=un)
        self.empty("cvParam", **a)

    def user(self, name, value="", typ="xsd:string", unit=None):
        a = {"name": name, "value": value, "type": typ}
        if unit:
            ua, un = unit
            a.update(unitCvRef=ua.split(":")[0].replace("MS", "PSI-MS"), unitAccession=ua, unitName=un)
        self.empty("userParam", **a)


UO_SECOND, UO_MINUTE, UO_PPM, UO_COUNT = ("UO:0000010", "second"), ("UO:0000031", "minute"), \
    ("UO:0000169", "parts per million"), ("UO:0000189", "count unit")


def _mod_cv(w, m):
    """cvParam(s) for one modification dict {uid, name, label}."""
    if m.get("uid") is not None and m.get("name"):
        w.cv(f"UNIMOD:{m['uid']}", m["name"], ref="UNIMOD")
    else:
        w.cv("MS:1001460", "unknown modification", value=m.get("label") or "")


def _write_mzid(out: Path, ctx: dict, job=None):
    tmp = out.with_name(f".{out.name}.partial")
    v = "1.1.0"
    ns = MZID_NS[v]
    s = ctx["settings"]
    with open(tmp, "w", encoding="utf-8", buffering=1 << 20) as fh:
        w = _XW(fh)
        fh.write("<?xml version='1.0' encoding='utf-8'?>\n")
        w.start("MzIdentML", xmlns=ns, **{"xmlns:xsi": "http://www.w3.org/2001/XMLSchema-instance",
                                          "xsi:schemaLocation": f"{ns} ../../schema/mzIdentML1.1.0.xsd"},
                id=ctx["mzid_id"], version=v,
                creationDate=_dt.datetime.now(_dt.timezone.utc).replace(microsecond=0).isoformat().replace("+00:00", "Z"))
        w.start("cvList")
        psv = _psi_ms().get("version") or None
        w.empty("cv", id="PSI-MS", fullName="PSI-MS", uri="https://raw.githubusercontent.com/HUPO-PSI/psi-ms-CV/master/psi-ms.obo",
                version=psv)
        w.empty("cv", id="UNIMOD", fullName="UNIMOD", uri="http://www.unimod.org/obo/unimod.obo")
        w.empty("cv", id="UO", fullName="UNIT-ONTOLOGY", uri="http://ontologies.berkeleybop.org/uo.obo")
        w.end("cvList")
        w.start("AnalysisSoftwareList")
        w.start("AnalysisSoftware", id="DIA-NN", name="DIA-NN", version=ctx["diann_version"],
                uri="https://github.com/vdemichev/DiaNN")
        w.start("SoftwareName")
        w.cv("MS:1003253", "DIA-NN")
        w.end("SoftwareName")
        w.end("AnalysisSoftware")
        w.start("AnalysisSoftware", id="PRIDE_Packager", name="PRIDE Packager", version=common.VERSION)
        w.start("SoftwareName")
        w.cv("MS:1000799", "custom unreleased software tool", value="PRIDE Packager (DIA-NN report to mzIdentML)")
        w.end("SoftwareName")
        w.end("AnalysisSoftware")
        w.end("AnalysisSoftwareList")

        # ---- sequences
        w.start("SequenceCollection")
        for acc, (sdb, desc, seq) in ctx["proteins"].items():
            w.start("DBSequence", id=ctx["dbseq_id"][acc], accession=acc, searchDatabase_ref=sdb,
                    length=len(seq) if seq else None)
            if seq:
                w.text("Seq", seq)
            if desc:
                w.cv("MS:1001088", "protein description", value=desc)
            w.end("DBSequence")
        _check(job)
        for modseq, (pid, seq, mods) in ctx["peptides"].items():
            w.start("Peptide", id=pid)
            w.text("PeptideSequence", seq)
            for pos, name, mass, aa, uid, label in mods:
                w.start("Modification", location=pos, residues=aa if aa in MONO else None,
                        monoisotopicMassDelta=mass)
                _mod_cv(w, {"uid": uid, "name": name, "label": label})
                w.end("Modification")
            w.end("Peptide")
        for eid, (pid, acc, st, en, pre, post) in ctx["evidences"].items():
            w.empty("PeptideEvidence", id=eid, peptide_ref=pid, dBSequence_ref=ctx["dbseq_id"][acc], start=st, end=en,
                    pre=pre, post=post, isDecoy=False)
        w.end("SequenceCollection")
        _prog(job, 0.2, "mzIdentML: sequences written")

        # ---- analysis
        w.start("AnalysisCollection")
        w.start("SpectrumIdentification", id="SI_1", spectrumIdentificationProtocol_ref="SIP_1",
                spectrumIdentificationList_ref="SIL_1")
        for sd in ctx["spectra_data"]:
            w.empty("InputSpectra", spectraData_ref=sd["id"])
        for sdb in ctx["search_dbs"]:
            w.empty("SearchDatabaseRef", searchDatabase_ref=sdb["id"])
        w.end("SpectrumIdentification")
        w.start("ProteinDetection", id="PD_1", proteinDetectionProtocol_ref="PDP_1", proteinDetectionList_ref="PDL_1")
        w.empty("InputSpectrumIdentifications", spectrumIdentificationList_ref="SIL_1")
        w.end("ProteinDetection")
        w.end("AnalysisCollection")

        w.start("AnalysisProtocolCollection")
        w.start("SpectrumIdentificationProtocol", id="SIP_1", analysisSoftware_ref="DIA-NN")
        w.start("SearchType")
        w.cv("MS:1001083", "ms-ms search")
        w.end("SearchType")
        w.start("AdditionalSearchParams")
        w.cv("MS:1001211", "parent mass type mono")
        w.cv("MS:1001256", "fragment mass type mono")
        for name, value in ctx["search_params"]:
            w.user(name, value)
        w.end("AdditionalSearchParams")
        mods = [(True, m) for m in s["fixed_mods"]] + [(False, m) for m in s["var_mods"]]
        if mods:
            w.start("ModificationParams")
            rules = {"N-term": ("MS:1001189", "modification specificity peptide N-term"),
                     "C-term": ("MS:1001190", "modification specificity peptide C-term"),
                     "Prot-N-term": ("MS:1002057", "modification specificity protein N-term"),
                     "Prot-C-term": ("MS:1002058", "modification specificity protein C-term")}
            for fixed, m in mods:
                toks = m.get("sites") or []
                letters = [t for t in toks if len(t) == 1]
                variants = ([(" ".join(letters), None)] if letters else []) + \
                    [(".", rules[t]) for t in toks if t in rules]
                for residues, rule in variants or [(".", None)]:
                    w.start("SearchModification", fixedMod=fixed,
                            massDelta=m.get("mass") if m.get("mass") is not None else 0, residues=residues)
                    if rule:
                        w.start("SpecificityRules")
                        w.cv(*rule)
                        w.end("SpecificityRules")
                    _mod_cv(w, m)
                    w.end("SearchModification")
            w.end("ModificationParams")
        enz = ENZYMES.get(s["cut"])
        w.start("Enzymes")
        w.start("Enzyme", id="ENZ_1", missedCleavages=s["missed_cleavages"], semiSpecific=False)
        if enz:
            w.text("SiteRegexp", enz[2])
            w.start("EnzymeName")
            w.cv(enz[0], enz[1])
            w.end("EnzymeName")
        else:
            w.start("EnzymeName")
            w.user(f"DIA-NN cut rule {s['cut']}")
            w.end("EnzymeName")
        w.end("Enzyme")
        w.end("Enzymes")
        for tag, ppm in (("FragmentTolerance", s.get("ms2_ppm")), ("ParentTolerance", s.get("ms1_ppm"))):
            if ppm:
                w.start(tag)
                w.cv("MS:1001412", "search tolerance plus value", value=ppm, unit=UO_PPM)
                w.cv("MS:1001413", "search tolerance minus value", value=ppm, unit=UO_PPM)
                w.end(tag)
        w.start("Threshold")
        w.cv("MS:1002354", "PSM-level q-value", value=s["fdr"])
        w.end("Threshold")
        w.end("SpectrumIdentificationProtocol")
        w.start("ProteinDetectionProtocol", id="PDP_1", analysisSoftware_ref="DIA-NN")
        w.start("Threshold")
        w.cv("MS:1002373", "protein group-level q-value", value=s["fdr"])
        w.end("Threshold")
        w.end("ProteinDetectionProtocol")
        w.end("AnalysisProtocolCollection")

        # ---- data
        w.start("DataCollection")
        w.start("Inputs")
        for sdb in ctx["search_dbs"]:
            w.start("SearchDatabase", id=sdb["id"], location=sdb["location"], name=sdb["name"],
                    numDatabaseSequences=sdb["n"], numResidues=sdb["residues"])
            w.start("FileFormat")
            w.cv("MS:1001348", "FASTA format")
            w.end("FileFormat")
            w.start("DatabaseName")
            w.user(sdb["name"])
            w.end("DatabaseName")
            w.end("SearchDatabase")
        for sd in ctx["spectra_data"]:
            w.start("SpectraData", id=sd["id"], location=sd["location"], name=sd["name"])
            w.start("FileFormat")
            w.cv(*sd["format"])
            w.end("FileFormat")
            w.start("SpectrumIDFormat")
            w.cv(*sd["id_format"])
            w.end("SpectrumIDFormat")
            w.end("SpectraData")
        w.end("Inputs")
        w.start("AnalysisData")
        w.start("SpectrumIdentificationList", id="SIL_1")
        n_sir = len(ctx["sirs"])
        for i, sir in enumerate(ctx["sirs"]):
            if i % 2000 == 0:
                _prog(job, 0.3 + 0.5 * i / max(1, n_sir), f"mzIdentML: spectrum {i:,} of {n_sir:,}")
            w.start("SpectrumIdentificationResult", id=sir["id"], spectrumID=sir["spectrumID"],
                    spectraData_ref=sir["sd"])
            for it in sir["items"]:
                w.start("SpectrumIdentificationItem", id=it["id"], chargeState=it["z"],
                        experimentalMassToCharge=it["exp_mz"], calculatedMassToCharge=it["calc_mz"],
                        peptide_ref=it["pep"], rank=1, passThreshold=True)
                for e in it["evidence"]:
                    w.empty("PeptideEvidenceRef", peptideEvidence_ref=e)
                r = it["row"]
                w.cv("MS:1002354", "PSM-level q-value", value=r["q"])
                if r.get("gq") is not None:
                    w.cv("MS:1002350", "PSM-level global FDR", value=r["gq"])
                if r.get("pep") is not None:
                    w.cv("MS:1002351", "PSM-level local FDR", value=r["pep"])
                if r.get("cscore") is not None:
                    w.cv("MS:1001143", "PSM-level search engine specific statistic", value=r["cscore"])
                w.cv("MS:1000894", "retention time", value=round(r["rt"] * 60, 6), unit=UO_SECOND)
                w.user("DIA-NN precursor id", r["precursor_id"])
                if r.get("quantity") is not None:
                    w.user("DIA-NN Precursor.Quantity", r["quantity"])
                w.user("experimental m/z note", "DIA-NN does not report a measured precursor m/z; theoretical value given")
                w.end("SpectrumIdentificationItem")
            w.cv("MS:1000016", "scan start time", value=sir["rt"], unit=UO_MINUTE)
            w.end("SpectrumIdentificationResult")
        w.end("SpectrumIdentificationList")
        _check(job)
        w.start("ProteinDetectionList", id="PDL_1")
        for g in ctx["groups"]:
            w.start("ProteinAmbiguityGroup", id=g["id"])
            for h in g["hyps"]:
                w.start("ProteinDetectionHypothesis", id=h["id"], dBSequence_ref=h["dbseq"], passThreshold=h["pass"])
                for eid, siis in h["peps"].items():
                    w.start("PeptideHypothesis", peptideEvidence_ref=eid)
                    for sii in siis:
                        w.empty("SpectrumIdentificationItemRef", spectrumIdentificationItem_ref=sii)
                    w.end("PeptideHypothesis")
                w.end("ProteinDetectionHypothesis")
            if g["q"] is not None:
                w.cv("MS:1002373", "protein group-level q-value", value=g["q"])
            w.cv("MS:1002415", "protein group passes threshold", value="true" if g["pass"] else "false")
            w.end("ProteinAmbiguityGroup")
        w.cv("MS:1002404", "count of identified proteins", value=ctx["n_groups_pass"], unit=UO_COUNT)
        w.end("ProteinDetectionList")
        w.end("AnalysisData")
        w.end("DataCollection")
        w.end("MzIdentML")
    os.replace(tmp, out)


# ====================================================================================== mzTab writer
def _cvp(cv, acc, name, value=""):
    value = str(value).replace(",", ";") if value is not None else ""
    return f"[{cv}, {acc}, {name}, {value}]"


def _write_mztab(out: Path, ctx: dict, job=None):
    s = ctx["settings"]
    sw = _cvp("MS", "MS:1003253", "DIA-NN", ctx["diann_version"])
    runs = ctx["runs"]
    has_pep = ctx["has_pep_col"]
    mode = (s.get("mztab_mode") or "Summary").capitalize()
    L = []
    mtd = [("mzTab-version", "1.0.0"), ("mzTab-mode", mode), ("mzTab-type", "Identification"),
           ("mzTab-ID", s.get("mztab_id") or ctx["prefix"]),
           ("title", s.get("title") or f"DIA-NN {ctx['diann_version']} identifications"),
           ("description", s.get("description") or
            f"DIA-NN {ctx['diann_version']} identifications at {s['fdr']:g} run-level precursor q-value, converted from "
            f"{ctx['report_name']} by PRIDE Packager. DIA: spectra_ref is the MS2 spectrum DIA-NN used for each "
            "precursor (MS2.Scan) or, where marked, the nearest MS2 spectrum in retention time.")]
    sp = s.get("species")
    if sp:
        if isinstance(sp, dict):
            mtd.append(("sample[1]-species[1]", _cvp("NEWT", sp.get("accession", ""), sp.get("name", ""))))
        else:
            mtd.append(("sample[1]-species[1]", str(sp)))
    for i, r in enumerate(runs, 1):
        sd = r["spectra_data"]
        mtd += [(f"ms_run[{i}]-format", _cvp("MS", *sd["format"])),
                (f"ms_run[{i}]-location", "file://" + sd["location"]),
                (f"ms_run[{i}]-id_format", _cvp("MS", *sd["id_format"]))]
    mtd.append(("software[1]", sw))
    for j, txt in enumerate(ctx["setting_lines"], 1):
        mtd.append((f"software[1]-setting[{j}]", txt))
    k = 2
    if ctx["trfp"]:
        mtd.append((f"software[{k}]", _cvp("MS", "MS:1003145", "ThermoRawFileParser", ctx["trfp"])))
        k += 1
    mtd.append((f"software[{k}]", _cvp("MS", "MS:1000799", "custom unreleased software tool",
                                       f"PRIDE Packager {common.VERSION}")))
    mtd += [("protein_search_engine_score[1]", _cvp("MS", "MS:1002373", "protein group-level q-value")),
            ("psm_search_engine_score[1]", _cvp("MS", "MS:1002354", "PSM-level q-value"))]
    if has_pep:
        mtd.append(("psm_search_engine_score[2]", _cvp("MS", "MS:1002351", "PSM-level local FDR")))
    for kind, mods, none in (("fixed_mod", s["fixed_mods"], ("MS:1002453", "No fixed modifications searched")),
                             ("variable_mod", s["var_mods"], ("MS:1002454", "No variable modifications searched"))):
        i = 0
        for m in mods:                       # one entry per (modification, site), as mzTab expects
            for t in (m.get("sites") or [None]):
                i += 1
                mtd.append((f"{kind}[{i}]", _mzt_mod(m)))
                if t:
                    mtd.append((f"{kind}[{i}]-site", "N-term" if t == "Prot-N-term" else
                                "C-term" if t == "Prot-C-term" else t))
                    if t.startswith("Prot-"):
                        mtd.append((f"{kind}[{i}]-position", "Protein " + t[5:]))
        if not i:
            mtd.append((f"{kind}[1]", _cvp("MS", *none)))
    mtd.append(("false_discovery_rate", _cvp("MS", "MS:1002350", "PSM-level global FDR", s["fdr"])))
    L += [f"MTD\t{k_}\t{v_}" for k_, v_ in mtd]
    L.append("")
    species_name = (sp.get("name") if isinstance(sp, dict) else None) or "null"
    taxid = (sp.get("accession") if isinstance(sp, dict) else None) or "null"
    prt = ["accession", "description", "taxid", "species", "database", "database_version", "search_engine",
           "best_search_engine_score[1]"]
    for i in range(1, len(runs) + 1):
        prt.append(f"search_engine_score[1]_ms_run[{i}]")
    for i in range(1, len(runs) + 1):
        prt += [f"num_psms_ms_run[{i}]", f"num_peptides_distinct_ms_run[{i}]", f"num_peptides_unique_ms_run[{i}]"]
    prt += ["ambiguity_members", "modifications", "uri", "go_terms", "protein_coverage", "opt_global_protein_group"]
    L.append("PRH\t" + "\t".join(prt))
    for g in ctx["groups"]:
        cells = [g["lead"], (g["desc"] or "null").replace("\t", " "), taxid, species_name, g["db"], "null", sw,
                 _num(g["q"])]
        cells += [_num(g["q_run"].get(i)) for i in range(len(runs))]
        for i in range(len(runs)):
            st = g["run_stats"].get(i, (0, 0, 0))
            cells += [str(x) for x in st]
        cells += [",".join(g["members"]) or "null", "null", "null", "null",
                  f"{g['coverage']:.4f}" if g["coverage"] is not None else "null", g["name"]]
        L.append("PRT\t" + "\t".join(cells))
    L.append("")
    psh = ["sequence", "PSM_ID", "accession", "unique", "database", "database_version", "search_engine",
           "search_engine_score[1]"] + (["search_engine_score[2]"] if has_pep else []) + \
        ["modifications", "retention_time", "charge", "exp_mass_to_charge", "calc_mass_to_charge", "spectra_ref",
         "pre", "post", "start", "end", "opt_global_precursor_id", "opt_global_protein_group",
         "opt_global_precursor_quantity", "opt_global_cscore", "opt_global_spectrum_match"]
    L.append("PSH\t" + "\t".join(psh))
    with open(out.with_name(f".{out.name}.partial"), "w", encoding="utf-8", buffering=1 << 20) as fh:
        fh.write("\n".join(L) + "\n")
        n = 0
        for p in ctx["psm_rows"]:
            r = p["row"]
            base = [p["seq"], str(p["psm_id"])]
            tail = [p["mods"], f"{r['rt'] * 60:.2f}", str(r["charge"]), "null", _num(p["calc_mz"], "%.6f"),
                    p["spectra_ref"]]
            for acc, db, (st, en, pre, post) in p["ev"]:
                cells = base + [acc, p["unique"], db, "null", sw, _num(r["q"])] + \
                    ([_num(r.get("pep"))] if has_pep else []) + tail + \
                    [pre or "null", post or "null", _num(st), _num(en), r["precursor_id"], r["protein_group"],
                     _num(r.get("quantity")), _num(r.get("cscore")), p["match"]]
                fh.write("PSM\t" + "\t".join(cells) + "\n")
                n += 1
            if n % 50000 == 0:
                _check(job)
    os.replace(out.with_name(f".{out.name}.partial"), out)
    return n


def _num(x, f="%.6g"):
    if x is None:
        return "null"
    try:
        if isinstance(x, float) and not math.isfinite(x):
            return "null"
    except TypeError:
        pass
    if isinstance(x, (int,)) and not isinstance(x, bool):
        return str(x)
    try:
        return f % float(x)
    except (TypeError, ValueError):
        return str(x)


def _mzt_mod(m):
    if m.get("uid") is not None and m.get("name"):
        return _cvp("UNIMOD", f"UNIMOD:{m['uid']}", m["name"])
    return _cvp("MS", "MS:1001460", "unknown modification", m.get("label") or "")


def _mzt_mods(mods):
    out = []
    for pos, name, mass, aa, uid, label in mods:
        if uid is not None:
            out.append(f"{pos}-UNIMOD:{uid}")
        elif mass is not None:
            out.append(f"{pos}-CHEMMOD:{mass:+g}")
        else:
            out.append(f"{pos}-{_cvp('MS', 'MS:1001460', 'unknown modification', label)}")
    return ",".join(out) or "null"


# ====================================================================================== DIA-NN -> mzid + mzTab
def _as_list(x):
    if x is None:
        return []
    if isinstance(x, dict):
        return list(x.items())
    if isinstance(x, (str, Path)):
        return [x]
    return list(x)


def _match_runs(runs, files, kind, warnings):
    """{run name: Path} pairing report runs with given peak/raw files by file stem."""
    if not files:
        return {}
    items = _as_list(files)
    pairs = {}
    if items and isinstance(items[0], tuple):          # dict {run or name: path}
        for k, pth in items:
            pairs[_stem(k)] = Path(pth)
        paths = [Path(pth) for _, pth in items]
    else:
        paths = [Path(x) for x in items]
    by_stem = {_stem(pth.name): pth for pth in paths}
    out = {}
    for run, fname in runs:
        for key in (_stem(run), _stem(fname)):
            if key in pairs:
                out[run] = pairs[key]
                break
            if key in by_stem:
                out[run] = by_stem[key]
                break
    left = [pth for pth in paths if pth not in out.values()]
    unmatched = [r for r, _ in runs if r not in out]
    if len(unmatched) == 1 and len(left) == 1:
        out[unmatched[0]] = left[0]
        warnings.append(f"{kind} file {left[0].name} paired with run {unmatched[0]} although the names differ")
    elif unmatched and left:
        warnings.append(f"no {kind} file matched run(s) {', '.join(unmatched[:5])}")
    return out


FILE_FORMATS = {".mzml": ("MS:1000584", "mzML format"), ".raw": ("MS:1000563", "Thermo RAW format"),
                ".mgf": ("MS:1001062", "Mascot MGF format"), ".mzxml": ("MS:1000566", "ISB mzXML format"),
                ".wiff": ("MS:1000562", "ABI WIFF format"), ".d": ("MS:1002817", "Bruker TDF format")}
ID_FORMATS = {"Thermo nativeID format": "MS:1000768", "Bruker TDF nativeID format": "MS:1002818",
              "WIFF nativeID format": "MS:1000770", "Waters nativeID format": "MS:1000769",
              "multiple peak list nativeID format": "MS:1000774", "scan number only nativeID format": "MS:1000776",
              "spectrum identifier nativeID format": "MS:1000777", "mzML unique identifier": "MS:1001530"}


def _file_format(name):
    low = str(name).lower()
    if low.endswith(".gz"):
        low = low[:-3]
    return FILE_FORMATS.get(Path(low).suffix, ("MS:1000584", "mzML format"))


def diann_to_standard(report, fasta, out_dir, prefix, peak_files=None, raw_files=None, settings=None, job=None,
                      formats=("mzid", "mztab")) -> dict:
    """DIA-NN main report (1.8.x report.tsv, 1.9.x / 2.x report.parquet) -> mzIdentML 1.1 and/or mzTab 1.0.

    peak_files / raw_files: list of paths or {run name: path}; the mzML of each run is needed to reference the right
    spectra (see module notes). settings: optional overrides (enzyme, missed_cleavages, fdr, fixed_mods,
    variable_mods, precursor/fragment_tolerance_ppm, species {accession, name}, title, description, log, mztab_mode).
    """
    t0 = time.time()
    report, out_dir = Path(report), Path(out_dir)
    fastas = [Path(f) for f in _as_list(fasta)]
    if not report.exists():
        raise UserFacingError(f"DIA-NN report not found: {report}")
    for f in fastas:
        if not f.exists():
            raise UserFacingError(f"FASTA file not found: {f}")
    if not fastas:
        raise UserFacingError("The FASTA database that was searched is needed to write mzIdentML/mzTab.")
    out_dir.mkdir(parents=True, exist_ok=True)
    prefix = re.sub(r"[^A-Za-z0-9._-]+", "_", str(prefix)).strip("_") or "DIANN"
    warnings: list[str] = []
    fdr = float((settings or {}).get("fdr") or DIANN_DEFAULTS["fdr"])

    # ---- report
    _prog(job, 0.01, f"Reading {report.name}")
    df, cols = _read_report(report, fdr, job)
    if not len(df):
        raise UserFacingError(f"{report.name} has no precursors at q-value <= {fdr:g}.")
    version_cols = _diann_version_from_columns(report, cols)
    # parse modified sequences (once per distinct string)
    parsed, report_mods = {}, collections.defaultdict(set)
    for ms_ in df["modseq"].unique():
        try:
            seq, mods = parse_modseq(ms_)
        except ValueError as e:
            raise UserFacingError(f"Cannot read the modified sequence '{ms_}' in the report ({e}).") from e
        parsed[ms_] = (seq, mods)
        for pos, name, mass, aa, uid, label in mods:
            report_mods[(uid, label if uid is None else f"UniMod:{uid}")].add(aa)
    unknown = sorted({lab for (uid, lab) in report_mods if uid is None or unimod(uid) is None})
    if unknown:
        warnings.append("modification(s) not in UniMod tables, written as 'unknown modification': " + ", ".join(unknown))
    s = _settings(report, report_mods, settings, warnings)
    # the threshold actually applied: the one given, else 1% (or the log's, when stricter)
    applied = fdr if (settings or {}).get("fdr") else min(fdr, s["fdr"])
    if applied < fdr:
        df = df[df["q"] <= applied].reset_index(drop=True)
    if s["fdr"] > applied:
        warnings.append(f"DIA-NN filtered at q-value {s['fdr']:g}; identifications re-filtered at {applied:g}")
    s["fdr"] = applied
    diann_version = s.get("diann_version") or s.get("log_version") or version_cols
    _check(job)

    # per-row numbers
    df["seq_"] = df["modseq"].map(lambda x: parsed[x][0])
    if "seq" in df:
        bad = df[(df["seq"].astype(str) != df["seq_"])]
        if len(bad):
            warnings.append(f"{len(bad)} row(s): Stripped.Sequence differs from Modified.Sequence; the latter is used")
    if "charge" not in df:
        df["charge"] = df["precursor_id"].astype(str).str.extract(r"(\d+)$")[0]
    df["charge"] = df["charge"].astype(int)
    if "precursor_id" not in df:
        df["precursor_id"] = df["modseq"].astype(str) + df["charge"].astype(str)
    df["calc_mz"] = [_calc_mz(parsed[m][0], parsed[m][1], z) for m, z in zip(df["modseq"], df["charge"])]
    if "precursor_mz" in df:
        df["_mz_check"] = df["precursor_mz"].astype(float)
        df["calc_mz"] = df["calc_mz"].where(df["calc_mz"].notna(), df["precursor_mz"])
    else:
        df["_mz_check"] = df["calc_mz"]
    if df["calc_mz"].isna().any():
        n = int(df["calc_mz"].isna().sum())
        warnings.append(f"{n} precursor m/z value(s) could not be computed (unknown modification mass); written as 0")
        df["calc_mz"] = df["calc_mz"].fillna(0.0)
        df["_mz_check"] = df["_mz_check"].fillna(0.0)
    for c in ("q", "pep", "gq", "pg_q", "rt", "cscore", "quantity"):
        if c in df:
            df[c] = df[c].astype(float)
    run_names = list(dict.fromkeys(df["run"].astype(str)))
    run_files = {r: str(df.loc[df["run"] == r, "file"].iloc[0]) for r in run_names}
    _prog(job, 0.1, f"{len(df):,} precursors in {len(run_names)} run(s)")

    # ---- FASTA
    proteins_db, aliases, search_dbs = {}, {}, []
    for i, f in enumerate(fastas, 1):
        seqs = _read_fasta(f)
        sid = f"SDB_{i}"
        search_dbs.append({"id": sid, "name": f.name, "location": f.name, "n": len(seqs),
                           "residues": sum(len(v[1]) for v in seqs.values())})
        for acc, (desc, seq) in seqs.items():
            proteins_db.setdefault(acc, (sid, desc, seq, f.name))
        for a, acc in _fasta_aliases(seqs).items():
            aliases.setdefault(a, acc)
    _check(job)

    # ---- spectra: match runs to peak/raw files, map rows to spectra
    rows_by_run = {r: df.index[df["run"].astype(str) == r].tolist() for r in run_names}
    peak_map = _match_runs([(r, run_files[r]) for r in run_names], peak_files, "peak", warnings)
    raw_map = _match_runs([(r, run_files[r]) for r in run_names], raw_files, "raw", warnings)
    spec_index = [None] * len(df)
    run_info, trfp = [], ""
    spectrum_ref_kinds = set()
    for ri, run in enumerate(run_names):
        pk = peak_map.get(run)
        sd = {"id": f"SD_{ri + 1}"}
        table = None
        if pk is not None and pk.name.lower().endswith((".mzml", ".mzml.gz")) and pk.exists():
            span = (0.12 + 0.45 * ri / len(run_names), 0.12 + 0.45 * (ri + 1) / len(run_names))
            _prog(job, span[0], f"Reading spectra of {pk.name}")
            table = _mzml_scan_table(pk, _Sub(job, *span))
            idx, method = _resolve_run(rows_by_run[run], df, table, warnings, run)
            for j, row_i in enumerate(rows_by_run[run]):
                spec_index[row_i] = idx[j]
            idfmt = table["native_id_format"] or "mzML unique identifier"
            sd.update(location=pk.name, name=pk.name, format=_file_format(pk.name),
                      id_format=(ID_FORMATS.get(idfmt, "MS:1001530"), idfmt))
            rawp = raw_map.get(run)
            if (settings or {}).get("reference") == "raw" and rawp is not None and idfmt == "Thermo nativeID format" \
                    and str(rawp).lower().endswith(".raw"):
                # The mzML was only used to find the right scans; the package refers to the raw file, whose Thermo
                # nativeIDs ("controllerType=0 controllerNumber=1 scan=N") are the same as in the mzML.
                sd.update(location=rawp.name, name=rawp.name, format=_file_format(rawp.name))
            names = (settings or {}).get("location_names") or {}
            if sd["location"] in names:
                sd.update(location=names[sd["location"]], name=names[sd["location"]])
            for sw_ in table["software"]:
                if sw_.lower().startswith("thermorawfileparser"):
                    trfp = sw_.split(" ", 1)[1] if " " in sw_ else ""
            spectrum_ref_kinds.add("MS2.Scan nativeID" if method.startswith("MS2.Scan") else "retention time + isolation window")
        else:
            if pk is not None and not pk.name.lower().endswith((".mzml", ".mzml.gz")):
                warnings.append(f"run {run}: peak file {pk.name} is not mzML; spectra cannot be resolved")
            src = pk or raw_map.get(run)
            loc = src.name if src is not None else re.split(r"[\\/]", run_files[run])[-1]
            fmt = _file_format(loc)
            idfmt = "Thermo nativeID format" if fmt[0] in ("MS:1000563", "MS:1000584") else "mzML unique identifier"
            sd.update(location=loc, name=loc, format=fmt, id_format=(ID_FORMATS[idfmt], idfmt))
            spectrum_ref_kinds.add("retention time")
            warnings.append(f"run {run}: no mzML given, so spectra are referenced by retention time only; this "
                            "mzIdentML cannot be used for a COMPLETE submission (give the run's mzML)")
        run_info.append({"run": run, "file": run_files[run], "spectra_data": sd, "table": table,
                         "peak_file": str(pk) if pk else "", "raw_file": str(raw_map.get(run) or ""),
                         "n_psms": len(rows_by_run[run])})
    _check(job)
    _prog(job, 0.58, "Building identifications")

    # ---- peptides, evidences, proteins
    pid_cache, pid_used = {}, set()

    def pid_of(modseq):
        if modseq not in pid_cache:
            base = "PEP_" + re.sub(r"[^A-Za-z0-9]", "_", modseq)
            pid, k = base, 1
            while pid in pid_used:
                k += 1
                pid = f"{base}_{k}"
            pid_cache[modseq] = pid
            pid_used.add(pid)
        return pid_cache[modseq]
    peptides = collections.OrderedDict()
    evidences = collections.OrderedDict()
    used_prot = collections.OrderedDict()
    ev_cache = {}
    missing_prot, not_found = set(), 0
    row_ev = []
    for r in df.itertuples(index=False):
        seq, mods = parsed[r.modseq]
        pid = pid_of(r.modseq)
        peptides.setdefault(r.modseq, (pid, seq, mods))
        evs = []
        for acc in str(r.protein_ids).split(";"):
            acc = acc.strip()
            if not acc:
                continue
            fa = acc if acc in proteins_db else aliases.get(acc)
            if fa is None:
                missing_prot.add(acc)
                if acc not in used_prot:
                    used_prot[acc] = ("SDB_1", "", "", search_dbs[0]["name"])
                hits = [(None, None, None, None)]
            else:
                if acc not in used_prot:
                    used_prot[acc] = proteins_db[fa]
                key = (seq, fa)
                if key not in ev_cache:
                    ev_cache[key] = _evidence(seq, proteins_db[fa][2])
                hits = ev_cache[key] or [(None, None, None, None)]
                if not ev_cache[key]:
                    not_found += 1
            for h in hits:
                eid = f"PE_{pid[4:]}_{acc}_{h[0]}" if h[0] is not None else f"PE_{pid[4:]}_{acc}"
                evidences.setdefault(eid, (pid, acc) + h)
                evs.append((acc, eid, h))
        row_ev.append(evs)
    if missing_prot:
        warnings.append(f"{len(missing_prot)} protein accession(s) of the report are not in the FASTA (e.g. "
                        f"{', '.join(sorted(missing_prot)[:5])}); written without sequence")
    if not_found:
        warnings.append(f"{not_found} peptide/protein pair(s): peptide not found in the protein sequence")
    if any(not e for e in row_ev):
        raise UserFacingError("Some report rows list no protein; the report looks damaged.")
    dbseq_id = {acc: "DBSeq_" + acc for acc in used_prot}
    proteins = collections.OrderedDict((acc, (v[0], v[1], v[2])) for acc, v in used_prot.items())
    _check(job)

    # ---- spectrum identification results
    multi = len(run_names) > 1
    run_of_row = df["run"].astype(str).map({r: i for i, r in enumerate(run_names)}).tolist()
    groups_sir = collections.OrderedDict()
    for i in range(len(df)):
        ri = run_of_row[i]
        si = spec_index[i]
        key = (ri, "s", si) if si is not None and si >= 0 else (ri, "r", round(float(df.at[i, "rt"]), 6))
        groups_sir.setdefault(key, []).append(i)
    recs = df.to_dict("records")

    def spec_key(ri, kind, val):
        tab = run_info[ri]["table"]
        if kind == "s":
            sid = tab["ids"][val]
            m = re.search(r"scan=(\d+)", sid)
            k = m.group(1) if m else str(val)
            return sid, k, tab["rt"][val]
        return f"rt={val * 60:.3f}", f"RT{val * 60:.3f}".replace(".", "_"), val
    sirs, sii_of_row = [], [None] * len(df)
    def sort_key(k):
        ri, kind, val = k
        if kind == "s":
            m = re.search(r"scan=(\d+)", run_info[ri]["table"]["ids"][val])
            return (ri, 0, int(m.group(1)) if m else val)
        return (ri, 1, val)
    order = sorted(groups_sir, key=sort_key)
    for key in order:
        ri, kind, val = key
        sid, k, srt = spec_key(ri, kind, val)
        tag = f"{ri + 1}_{k}" if multi else k
        items = []
        for n, i in enumerate(sorted(groups_sir[key], key=lambda j: recs[j]["q"]), 1):
            r = recs[i]
            iid = f"SII_{tag}_{n}"
            sii_of_row[i] = iid
            items.append({"id": iid, "z": int(r["charge"]), "exp_mz": float(r["calc_mz"]), "calc_mz": float(r["calc_mz"]),
                          "pep": peptides[r["modseq"]][0], "evidence": [e for _, e, _ in row_ev[i]],
                          "row": {"q": r["q"], "gq": _nn(r.get("gq")), "pep": _nn(r.get("pep")),
                                  "cscore": _nn(r.get("cscore")), "rt": r["rt"], "precursor_id": r["precursor_id"],
                                  "quantity": _nn(r.get("quantity"))}})
        sirs.append({"id": f"SIR_{tag}", "spectrumID": sid, "sd": run_info[ri]["spectra_data"]["id"],
                     "rt": srt if srt == srt else min(recs[i]["rt"] for i in groups_sir[key]), "items": items})

    # ---- protein groups
    pgroups = collections.OrderedDict()
    for i, r in enumerate(recs):
        pgroups.setdefault(str(r.get("protein_group") or r["protein_ids"]), []).append(i)
    groups = []
    for gi, (grp, idxs) in enumerate(pgroups.items(), 1):
        qs = [recs[i].get("pg_q") for i in idxs if _nn(recs[i].get("pg_q")) is not None]
        q = min(qs) if qs else None
        passed = q is None or q <= s["fdr"]
        hyps = []
        for acc in [a.strip() for a in grp.split(";") if a.strip()]:
            peps = collections.OrderedDict()
            for i in idxs:
                for a, eid, _ in row_ev[i]:
                    if a == acc:
                        peps.setdefault(eid, [])
                        if sii_of_row[i] not in peps[eid]:
                            peps[eid].append(sii_of_row[i])
            if peps:
                hyps.append({"id": f"PDH_{gi}_{acc}", "dbseq": dbseq_id[acc], "pass": passed, "peps": peps})
        if not hyps:     # group names that are not among Protein.Ids: attach to the rows' first proteins
            peps = collections.OrderedDict()
            acc0 = row_ev[idxs[0]][0][0]
            for i in idxs:
                for a, eid, _ in row_ev[i]:
                    if a == acc0:
                        peps.setdefault(eid, []).append(sii_of_row[i])
            hyps.append({"id": f"PDH_{gi}_{acc0}", "dbseq": dbseq_id[acc0], "pass": passed, "peps": peps})
        lead = grp.split(";")[0].strip()
        lead_db = proteins.get(lead) or proteins[row_ev[idxs[0]][0][0]]
        seqs_run = collections.defaultdict(set)
        uniq_run = collections.defaultdict(set)
        psm_run = collections.Counter()
        q_run = {}
        for i in idxs:
            ri = run_of_row[i]
            psm_run[ri] += 1
            seqs_run[ri].add(df.at[i, "seq_"])
            if str(recs[i].get("proteotypic", "")).strip() in ("1", "1.0", "True", "true"):
                uniq_run[ri].add(df.at[i, "seq_"])
            pq_ = _nn(recs[i].get("pg_q"))
            if pq_ is not None:
                q_run[ri] = min(q_run.get(ri, pq_), pq_)
        cov = None
        prot_seq = lead_db[2] if lead_db else ""
        if prot_seq:
            mask = bytearray(len(prot_seq))
            for sq in {df.at[i, "seq_"] for i in idxs}:
                for st, en, _, _ in _evidence(sq, prot_seq):
                    mask[st - 1:en] = b"\x01" * (en - st + 1)
            cov = sum(mask) / len(prot_seq)
        db_name = next((d["name"] for d in search_dbs if d["id"] == (lead_db[0] if lead_db else "SDB_1")),
                       search_dbs[0]["name"])
        groups.append({"id": f"PAG_{gi}", "name": grp, "q": q, "pass": passed, "hyps": hyps, "lead": lead,
                       "members": [a.strip() for a in grp.split(";")[1:] if a.strip()],
                       "desc": lead_db[1] if lead_db else "", "db": db_name, "coverage": cov, "q_run": q_run,
                       "run_stats": {ri: (psm_run[ri], len(seqs_run[ri]), len(uniq_run[ri])) for ri in psm_run}})
    n_pass = sum(1 for g in groups if g["pass"])
    _check(job)

    # ---- settings text
    enz = ENZYMES.get(s["cut"])
    enz_txt = f"{enz[1]} (DIA-NN cut {s['cut']})" if enz else f"DIA-NN cut rule {s['cut']}"
    mods_txt = "; ".join(f"{'fixed' if m in s['fixed_mods'] else 'variable'} {m.get('name') or m.get('label')}"
                         f" ({', '.join(m.get('sites') or []) or 'any'})" for m in s["fixed_mods"] + s["var_mods"]) or "none"
    search_params = [("enzyme", enz_txt), ("missed cleavages", str(s["missed_cleavages"])),
                     ("peptide length", f"{s['min_len']}-{s['max_len']}"),
                     ("precursor charge", f"{s['min_charge']}-{s['max_charge']}"),
                     ("precursor m/z range", f"{s['min_pr_mz']:g}-{s['max_pr_mz']:g}"),
                     ("fragment m/z range", f"{s['min_fr_mz']:g}-{s['max_fr_mz']:g}"),
                     ("modifications", mods_txt)]
    if s.get("met_excision"):
        search_params.append(("N-terminal methionine excision", "allowed"))
    if s.get("library_free"):
        search_params.append(("DIA-NN library-free search (in silico predicted library)",
                              "FASTA digest, deep-learning predicted spectra and RTs"))
    if s.get("tolerance_note"):
        search_params.append(("mass accuracy", s["tolerance_note"]))
    if s.get("ms1_recommended") and not s.get("ms1_ppm"):
        search_params.append(("DIA-NN recommended MS1 mass accuracy (ppm)", f"{s['ms1_recommended']:g}"))
    if s.get("protein_inference"):
        search_params.append(("protein inference", s["protein_inference"]))
    kinds = sorted(spectrum_ref_kinds)
    search_params.append(("spectrum reference", "; ".join({
        "MS2.Scan nativeID": "MS2.Scan (the MS2 spectrum DIA-NN used, nearest the elution apex), as mzML nativeID",
        "retention time + isolation window": "nearest MS2 spectrum in RT whose isolation window contains the precursor",
        "retention time": "retention time only (no mzML given)"}[k] for k in kinds)))
    setting_lines = [f"{enz_txt}; missed cleavages {s['missed_cleavages']}; {mods_txt}"
                     + ("; N-term Met excision" if s.get("met_excision") else ""),
                     f"peptide length {s['min_len']}-{s['max_len']}; charge {s['min_charge']}-{s['max_charge']}; "
                     f"precursor m/z {s['min_pr_mz']:g}-{s['max_pr_mz']:g}; fragment m/z {s['min_fr_mz']:g}-"
                     f"{s['max_fr_mz']:g}; q-value {s['fdr']:g}"]
    if s.get("ms2_ppm"):
        setting_lines.append(f"MS2 mass accuracy {s['ms2_ppm']:g} ppm" + (f" ({s['tolerance_note']})" if s.get('tolerance_note') else ""))

    # ---- mzTab PSM rows
    psm_rows = []
    for i, r in enumerate(recs):
        ri = run_of_row[i]
        si = spec_index[i]
        if si is not None and si >= 0:
            ref = f"ms_run[{ri + 1}]:{run_info[ri]['table']['ids'][si]}"
            match = "MS2.Scan" if "MS2.Scan nativeID" in spectrum_ref_kinds else "RT"
        else:
            ref = f"ms_run[{ri + 1}]:rt={r['rt'] * 60:.3f}"
            match = "none"
        prot = str(r.get("proteotypic", "")).strip()
        psm_rows.append({"seq": df.at[i, "seq_"], "psm_id": i + 1, "row": r, "mods": _mzt_mods(parsed[r["modseq"]][1]),
                         "calc_mz": r["calc_mz"], "spectra_ref": ref, "match": match,
                         "unique": "1" if prot in ("1", "1.0", "True", "true") else "0" if prot else "null",
                         "ev": [(a, used_prot[a][3], h) for a, _, h in row_ev[i]]})

    ctx = {"settings": s, "diann_version": diann_version, "proteins": proteins, "dbseq_id": dbseq_id,
           "peptides": peptides, "evidences": evidences, "search_dbs": search_dbs,
           "spectra_data": [ri["spectra_data"] for ri in run_info], "sirs": sirs, "groups": groups,
           "n_groups_pass": n_pass, "search_params": search_params, "mzid_id": prefix, "runs": run_info,
           "has_pep_col": "pep" in df, "setting_lines": setting_lines, "trfp": trfp, "prefix": prefix,
           "report_name": report.name, "psm_rows": psm_rows}
    result = {"mzid": None, "mztab": None, "n_psms": len(df), "n_peptides": len(peptides),
              "n_proteins": len(groups), "n_proteins_passing": n_pass, "n_spectra": len(sirs),
              "n_db_sequences": len(proteins), "n_peptide_evidences": len(evidences),
              "runs": [{"run": r["run"], "file": r["file"], "n_psms": r["n_psms"], "peak_file": r["peak_file"],
                        "raw_file": r["raw_file"], "spectra_data": r["spectra_data"]["location"]} for r in run_info],
              "diann_version": diann_version, "diann_version_from": "log" if s.get("log_version") else "columns",
              "settings_used": {k: v for k, v in s.items() if k not in ("species",)},
              "spectrum_reference": " + ".join(kinds) if kinds else "",
              "complete_ok": "retention time" not in spectrum_ref_kinds,
              "warnings": warnings}
    if "mzid" in formats:
        out = out_dir / f"{prefix}.mzid"
        _write_mzid(out, ctx, _Sub(job, 0.6, 0.85))
        result["mzid"] = str(out)
    if "mztab" in formats:
        out = out_dir / f"{prefix}.mzTab"
        _prog(job, 0.86, "Writing mzTab")
        result["n_mztab_psm_lines"] = _write_mztab(out, ctx, job)
        result["mztab"] = str(out)
    _prog(job, 0.93, "Checking the new files")
    val = {}
    if result["mzid"]:
        pk_files = {r["spectra_data"]["id"]: r["peak_file"] for r in run_info if r["table"] is not None}
        val["mzid"] = validate_mzid(result["mzid"], peak_files=pk_files or None)
        if not val["mzid"]["ok"]:
            warnings.append("the written mzIdentML did not pass its own check: "
                            + "; ".join((val["mzid"]["schema_errors"] + val["mzid"]["errors"])[:3]))
    if result["mztab"]:
        val["mztab"] = validate_mztab(result["mztab"])
        if not val["mztab"]["ok"]:
            warnings.append("the written mzTab did not pass its own check: " + "; ".join(val["mztab"]["errors"][:3]))
    result["validation"] = {k: {kk: vv for kk, vv in v.items() if kk in (
        "ok", "schema_ok", "errors", "schema_errors", "warnings", "missing_refs", "isolation_window_check")}
        for k, v in val.items()}
    result["seconds"] = round(time.time() - t0, 1)
    _prog(job, 1.0, f"Wrote {len(df):,} identifications")
    return result


def _nn(x):
    if x is None:
        return None
    try:
        if isinstance(x, float) and math.isnan(x):
            return None
    except TypeError:
        pass
    return x


# ====================================================================================== validators
def validate_mzml(path, quick=False, job=None) -> dict:
    """Check an mzML: index present and consistent, SHA-1 fileChecksum, spectrum count, well-formed XML (full mode).
    quick: header + index (+ checksum when the file is under 512 MB); full: one streaming pass over the whole file."""
    from lxml import etree
    t0 = time.time()
    p = Path(path)
    res = {"ok": False, "path": str(p), "size": None, "indexed": False, "sha1_ok": None, "sha1": None,
           "n_spectra": None, "n_spectra_declared": None, "n_index_entries": None, "native_id_format": "",
           "instrument": "", "instrument_cv": None, "errors": [], "warnings": [], "quick": bool(quick)}
    if not p.exists():
        res["errors"].append("file not found")
        return res
    res["size"] = p.stat().st_size
    head = _mzml_head(p)
    if "<mzML" not in head:
        res["errors"].append("not an mzML file (no <mzML> element at the start)")
        return res
    info = _mzml_header_info(p)
    res.update(native_id_format=info["native_id_format"], instrument=info["instrument_model"],
               instrument_cv=info["instrument_cv"], n_spectra_declared=info["declared_spectra"])
    if not info["native_id_format"]:
        res["warnings"].append("no nativeID format declared in sourceFileList")
    gz = p.name.lower().endswith(".gz")
    tail = _mzml_tail(p)
    res["indexed"] = tail["indexed"]
    if gz:
        res["warnings"].append("gzip-compressed mzML: PRIDE accepts it, but it has no usable byte index")
    elif "<indexedmzML" not in head:
        res["warnings"].append("not an indexed mzML (PRIDE accepts it; indexed mzML is preferred)")
    index = []
    if tail["indexed"]:
        if tail["index_offset"] >= res["size"]:
            res["errors"].append("indexListOffset points past the end of the file")
        else:
            with open(p, "rb") as f:
                f.seek(tail["index_offset"])
                if not f.read(64).lstrip().startswith(b"<indexList"):
                    res["errors"].append("indexListOffset does not point at <indexList>")
            if not res["errors"]:
                index = _mzml_index(p, tail)
                res["n_index_entries"] = len(index)
                if info["declared_spectra"] is not None and len(index) != info["declared_spectra"]:
                    res["errors"].append(f"index lists {len(index)} spectra, spectrumList count says "
                                         f"{info['declared_spectra']}")
                if index:
                    with open(p, "rb") as f:
                        picks = [index[0], index[-1]] + ([index[len(index) // 2]] if len(index) > 2 else [])
                        if not quick:
                            step = max(1, len(index) // 200)
                            picks += index[::step]
                        for sid, off in picks:
                            f.seek(off)
                            b = f.read(len(sid) + 400).decode("utf-8", "replace")
                            m = re.match(r'\s*<spectrum\b[^>]*\bid="([^"]*)"', b)
                            if not m or _xml_unescape(m.group(1)) != sid:
                                res["errors"].append(f"index offset for '{sid}' does not point at that spectrum")
                                break
        if tail["checksum"] is None and "<indexedmzML" in head:
            res["warnings"].append("indexed mzML without fileChecksum")
    want_sha = tail["checksum"] is not None and (not quick or res["size"] <= QUICK_SHA_LIMIT)
    if quick:
        res["n_spectra"] = len(index) if index else info["declared_spectra"]
        if want_sha:
            sha = hashlib.sha1()
            with open(p, "rb") as f:
                left = tail["checksum_end"]
                while left:
                    b = f.read(min(1 << 24, left))
                    if not b:
                        break
                    sha.update(b)
                    left -= len(b)
            res["sha1"] = sha.hexdigest()
            res["sha1_ok"] = res["sha1"] == tail["checksum"]
    else:
        sha = hashlib.sha1() if want_sha else None
        cut = tail["checksum_end"] or 0
        parser = etree.XMLPullParser(events=("end",), huge_tree=True,
                                     tag=(f"{{{MZML_NS}}}spectrum", f"{{{MZML_NS}}}chromatogram",
                                          f"{{{MZML_NS}}}offset"))
        n_spec, pos, last = 0, 0, 0.0
        index_ids = {sid for sid, _ in index} if index else None
        missing_from_index, n_idx_check = 0, 0
        try:
            with _open_bin(p) as fh:
                raw = fh.fileobj if hasattr(fh, "fileobj") else fh
                while True:
                    b = fh.read(1 << 23)
                    if not b:
                        break
                    if sha is not None and pos < cut:
                        sha.update(b[:cut - pos])
                    pos += len(b)
                    parser.feed(b)
                    for _, el in parser.read_events():
                        if _local(el.tag) == "spectrum":
                            n_spec += 1
                            if index_ids is not None:
                                n_idx_check += 1
                                if el.get("id") not in index_ids:
                                    missing_from_index += 1
                        _clear(el)
                    if time.time() - last > 0.5:
                        last = time.time()
                        try:
                            done = raw.tell()
                        except (OSError, AttributeError):
                            done = pos
                        _prog(job, min(0.99, done / max(1, res["size"])),
                              f"Checking {p.name}: {_gb(done)} of {_gb(res['size'])}, {n_spec:,} spectra")
                parser.close()
        except etree.XMLSyntaxError as e:
            res["errors"].append(f"XML error: {e}")
        res["n_spectra"] = n_spec
        if missing_from_index:
            res["errors"].append(f"{missing_from_index} spectra are not in the index")
        if info["declared_spectra"] is not None and n_spec != info["declared_spectra"] and not res["errors"]:
            res["errors"].append(f"file has {n_spec} spectra, spectrumList count says {info['declared_spectra']}")
        if sha is not None:
            res["sha1"] = sha.hexdigest()
            res["sha1_ok"] = res["sha1"] == tail["checksum"]
    if res["sha1_ok"] is False:
        res["errors"].append("SHA-1 fileChecksum does not match the file (the file is damaged or was edited)")
    if res["sha1_ok"] is None and tail["checksum"] and quick:
        res["warnings"].append("checksum not verified in the quick check (large file)")
    res["ok"] = not res["errors"]
    res["seconds"] = round(time.time() - t0, 1)
    _prog(job, 1.0, "mzML checked")
    return res


_schemas: dict = {}


def _schema(version: str):
    from lxml import etree
    fn = {"1.1.0": "mzIdentML1.1.0.xsd", "1.2.0": "mzIdentML1.2.0.xsd"}.get(version)
    if not fn or not (XSD_DIR / fn).exists():
        return None
    with _cv_lock:
        if version not in _schemas:
            _schemas[version] = etree.XMLSchema(etree.parse(str(XSD_DIR / fn)))
        return _schemas[version]


def _peak_ids(path, job=None):
    """(set of spectrum ids, n spectra, set of scan numbers) for an mzML or MGF peak file."""
    from lxml import etree
    p = Path(path)
    low = p.name.lower()
    if low.endswith((".mgf", ".mgf.gz")):
        n, titles = 0, set()
        with _open_bin(p) as f:
            for line in f:
                if line.startswith(b"BEGIN IONS"):
                    n += 1
                elif line.startswith(b"TITLE="):
                    titles.add(line[6:].strip().decode("utf-8", "replace"))
        return titles, n, set()
    idx = _mzml_index(p) if not low.endswith(".gz") else []
    if idx:
        ids = [sid for sid, _ in idx]
    else:
        ids = []
        total = p.stat().st_size
        with _open_bin(p) as fh:
            raw = fh.fileobj if hasattr(fh, "fileobj") else fh
            last = 0.0
            for _, el in etree.iterparse(fh, events=("end",), tag=f"{{{MZML_NS}}}spectrum", huge_tree=True):
                ids.append(el.get("id"))
                _clear(el)
                if time.time() - last > 0.5:
                    last = time.time()
                    _prog(job, min(0.99, raw.tell() / total), f"Reading spectrum ids of {p.name}: {len(ids):,}")
    scans = {int(m.group(1)) for m in (re.search(r"\bscan=(\d+)", s) for s in ids) if m}
    return set(ids), len(ids), scans


def validate_mzid(path, peak_files=None, job=None) -> dict:
    """Check an mzIdentML: PSI XSD (1.1.0 / 1.2.0, bundled), internal references, and (with peak_files: list of
    paths or {SpectraData location/name/id: path}) that every referenced spectrum exists in its peak file."""
    from lxml import etree
    t0 = time.time()
    p = Path(path)
    res = {"ok": False, "path": str(p), "version": "", "schema_ok": None, "schema_errors": [],
           "n_spectrum_identification_results": 0, "n_spectrum_identifications": 0, "n_spectrum_refs": 0,
           "n_peptides": 0, "n_peptide_evidences": 0, "n_db_sequences": 0, "n_protein_groups": 0,
           "missing_refs": {"count": 0, "examples": []}, "spectra_data_locations": [], "spectra_data": [],
           "errors": [], "warnings": []}
    if not p.exists():
        res["errors"].append("file not found")
        return res
    size = p.stat().st_size
    ids = {k: set() for k in ("Peptide", "PeptideEvidence", "DBSequence", "SpectraData", "SpectrumIdentificationItem")}
    refs = collections.defaultdict(set)
    sd_refs = collections.defaultdict(list)       # spectraData_ref -> [spectrumID]
    sir_mz = collections.defaultdict(list)        # spectraData_ref -> [(spectrumID, m/z of its first item)]
    cur_mz = None
    spectra_data = {}
    last = 0.0
    try:
        with _open_bin(p) as fh:
            raw = fh.fileobj if hasattr(fh, "fileobj") else fh
            for ev, el in etree.iterparse(fh, events=("start", "end"), huge_tree=True):
                tag = _local(el.tag)
                if ev == "start":
                    if tag == "MzIdentML":
                        res["version"] = el.get("version", "")
                        res["namespace"] = el.tag[1:].split("}")[0] if el.tag.startswith("{") else ""
                    continue
                if tag in ids and el.get("id"):
                    ids[tag].add(el.get("id"))
                if tag == "SpectraData":
                    fmt = [c.get("name") for c in el.iter() if _local(c.tag) == "cvParam"]
                    spectra_data[el.get("id")] = {"id": el.get("id"), "location": el.get("location", ""),
                                                  "name": el.get("name", ""), "params": fmt}
                elif tag == "SpectrumIdentificationItem":
                    res["n_spectrum_identifications"] += 1
                    if cur_mz is None:
                        try:
                            cur_mz = float(el.get("calculatedMassToCharge") or el.get("experimentalMassToCharge"))
                        except (TypeError, ValueError):
                            cur_mz = None
                    if el.get("peptide_ref"):
                        refs["Peptide"].add(el.get("peptide_ref"))
                    for c in el:
                        if _local(c.tag) == "PeptideEvidenceRef":
                            refs["PeptideEvidence"].add(c.get("peptideEvidence_ref"))
                elif tag == "SpectrumIdentificationResult":
                    res["n_spectrum_identification_results"] += 1
                    sd_refs[el.get("spectraData_ref")].append(el.get("spectrumID"))
                    if cur_mz is not None:
                        sir_mz[el.get("spectraData_ref")].append((el.get("spectrumID"), cur_mz))
                    cur_mz = None
                    _clear(el)
                elif tag == "PeptideEvidence":
                    res["n_peptide_evidences"] += 1
                    refs["Peptide"].add(el.get("peptide_ref"))
                    refs["DBSequence"].add(el.get("dBSequence_ref"))
                    _clear(el)
                elif tag == "Peptide":
                    res["n_peptides"] += 1
                    _clear(el)
                elif tag == "DBSequence":
                    res["n_db_sequences"] += 1
                    _clear(el)
                elif tag == "SpectrumIdentificationItemRef":
                    refs["SpectrumIdentificationItem"].add(el.get("spectrumIdentificationItem_ref"))
                elif tag == "PeptideHypothesis":
                    refs["PeptideEvidence"].add(el.get("peptideEvidence_ref"))
                elif tag == "ProteinDetectionHypothesis":
                    if el.get("dBSequence_ref"):
                        refs["DBSequence"].add(el.get("dBSequence_ref"))
                elif tag == "ProteinAmbiguityGroup":
                    res["n_protein_groups"] += 1
                    _clear(el)
                if time.time() - last > 0.5:
                    last = time.time()
                    try:
                        _prog(job, 0.5 * min(1.0, raw.tell() / max(1, size)),
                              f"Reading {p.name}: {res['n_spectrum_identification_results']:,} spectra")
                    except (OSError, AttributeError):
                        pass
    except etree.XMLSyntaxError as e:
        res["errors"].append(f"not well-formed XML: {e}")
        res["schema_ok"] = False
        res["seconds"] = round(time.time() - t0, 1)
        return res
    res["n_spectrum_refs"] = sum(len(v) for v in sd_refs.values())
    for kind, rs in refs.items():
        bad = rs - ids[kind] - {None}
        if bad:
            res["errors"].append(f"{len(bad)} reference(s) to missing {kind} (e.g. {sorted(bad)[0]})")
    for sdr in sd_refs:
        if sdr not in spectra_data:
            res["errors"].append(f"SpectrumIdentificationResult refers to unknown SpectraData {sdr}")
    res["spectra_data"] = list(spectra_data.values())
    res["spectra_data_locations"] = [d["location"] for d in spectra_data.values()]
    for sdr, lst in sd_refs.items():
        if len(set(lst)) != len(lst):
            res["warnings"].append(f"{len(lst) - len(set(lst))} spectrum(s) of {sdr} have more than one "
                                   "SpectrumIdentificationResult")
        if any(str(x).startswith("rt=") for x in lst[:100]):
            res["warnings"].append(f"spectra of {sdr} are referenced by retention time only (not a spectrum id)")

    # ---- schema
    ver = res["version"]
    ns = res.get("namespace", "")
    key = "1.2.0" if ns.endswith("/1.2") else "1.1.0" if ns.endswith("/1.1") else ver
    if ver and not ver.startswith(key[:3]):
        res["errors"].append(f"version attribute {ver} does not match the namespace {ns}")
    schema = _schema(key)
    if schema is None:
        res["warnings"].append(f"no bundled schema for mzIdentML {ver or ns}; schema not checked")
    else:
        _prog(job, 0.55, f"Checking {p.name} against the mzIdentML {key} schema")
        if size <= SMALL_FILE and not p.name.lower().endswith(".gz"):
            try:
                doc = etree.parse(str(p), etree.XMLParser(huge_tree=True))
                res["schema_ok"] = schema.validate(doc)
                res["schema_errors"] = [f"line {e.line}: {e.message}" for e in list(schema.error_log)[:20]]
                del doc
            except etree.XMLSyntaxError as e:
                res["schema_ok"], res["schema_errors"] = False, [str(e)]
        else:
            try:
                with _open_bin(p) as fh:
                    for _, el in etree.iterparse(fh, events=("end",), huge_tree=True, schema=schema):
                        if _local(el.tag) in ("SpectrumIdentificationResult", "PeptideEvidence", "Peptide",
                                              "DBSequence", "ProteinAmbiguityGroup"):
                            _clear(el)
                res["schema_ok"] = True
            except etree.XMLSyntaxError as e:
                res["schema_ok"], res["schema_errors"] = False, [f"{e} (first error only: large file)"]
    _check(job)

    # ---- spectra in peak files
    if peak_files:
        items = _as_list(peak_files)
        by_key = {}
        if items and isinstance(items[0], tuple):
            for k, v in items:
                by_key[str(k)] = Path(v)
                by_key[_stem(k)] = Path(v)
        paths = [Path(v) for _, v in items] if items and isinstance(items[0], tuple) else [Path(x) for x in items]
        by_stem = {_stem(x.name): x for x in paths}
        missing_total, examples = 0, []
        win = {"checked": 0, "outside": 0, "not_ms2": 0, "examples": []}
        nsd = max(1, len(spectra_data))
        for k, (sdid, sd) in enumerate(spectra_data.items()):
            pk = by_key.get(sdid) or by_key.get(sd["location"]) or by_key.get(sd["name"]) or \
                by_stem.get(_stem(sd["location"])) or by_stem.get(_stem(sd["name"]))
            if pk is None and len(spectra_data) == 1 and len(paths) == 1:
                pk = paths[0]
                res["warnings"].append(f"peak file {pk.name} assumed for SpectraData {sd['location']}")
            lst = sd_refs.get(sdid, [])
            if pk is None:
                res["warnings"].append(f"no peak file given for SpectraData {sd['location']}: its {len(lst)} spectrum "
                                       "references were not checked")
                continue
            if not pk.exists():
                res["errors"].append(f"peak file not found: {pk}")
                continue
            if _stem(pk.name) != _stem(sd["location"]):
                res["warnings"].append(f"SpectraData location {sd['location']} differs from the peak file name "
                                       f"{pk.name}; PRIDE matches them by file name")
            _prog(job, 0.6 + 0.35 * k / nsd, f"Reading spectrum ids of {pk.name}")
            pids, n, scans = _peak_ids(pk, _Sub(job, 0.6 + 0.35 * k / nsd, 0.6 + 0.35 * (k + 1) / nsd))
            for sid in lst:
                if sid in pids:
                    continue
                m = re.fullmatch(r"index=(\d+)", sid or "")
                if m and int(m.group(1)) < n:
                    continue
                m = re.fullmatch(r"scan=(\d+)", sid or "")
                if m and int(m.group(1)) in scans:
                    continue
                missing_total += 1
                if len(examples) < 10:
                    examples.append(f"{sd['location']}: {sid}")
            if pk.name.lower().endswith(".mzml") and sir_mz.get(sdid):
                wc = _window_check(pk, sir_mz[sdid])
                if wc:
                    for key_ in ("checked", "outside", "not_ms2"):
                        win[key_] += wc[key_]
                    win["examples"] += wc["examples"][:10 - len(win["examples"])]
        res["missing_refs"] = {"count": missing_total, "examples": examples}
        if missing_total:
            res["errors"].append(f"{missing_total} referenced spectra are not in the peak files")
        if win["checked"]:
            res["isolation_window_check"] = win
            bad = win["outside"] + win["not_ms2"]
            if bad > 0.05 * win["checked"]:
                res["errors"].append(f"{bad} of {win['checked']} checked identifications point at a spectrum whose "
                                     "isolation window does not contain the peptide m/z (wrong spectrum references)")
            elif bad:
                res["warnings"].append(f"{bad} of {win['checked']} checked identifications: peptide m/z outside the "
                                       "isolation window of the referenced spectrum")
    res["ok"] = bool(res["schema_ok"] is not False and not res["errors"])
    res["seconds"] = round(time.time() - t0, 1)
    _prog(job, 1.0, "mzIdentML checked")
    return res


def _window_check(mzml, refs, limit=20000, slack=1.5):
    """Do the referenced spectra isolate the identified peptide? Reads only the headers of the referenced spectra
    via the mzML index (an evenly spread sample of at most `limit`). slack (m/z) allows isotope-peak selection."""
    idx = dict(_mzml_index(mzml))
    if not idx:
        return None
    step = max(1, len(refs) // limit)
    out = {"checked": 0, "outside": 0, "not_ms2": 0, "examples": []}
    with open(mzml, "rb") as f:
        for sid, mz in refs[::step]:
            off = idx.get(sid)
            if off is None:
                continue
            f.seek(off)
            b = f.read(12000).decode("utf-8", "replace")
            b = b.split("<binaryDataArrayList", 1)[0]
            out["checked"] += 1
            lvl = re.search(r'accession="MS:1000511"[^>]*value="(\d+)"|value="(\d+)"[^>]*accession="MS:1000511"', b)
            lvl = int(next(g for g in lvl.groups() if g)) if lvl else None
            if lvl is not None and lvl < 2:
                out["not_ms2"] += 1
                if len(out["examples"]) < 10:
                    out["examples"].append(f"{sid}: MS{lvl} spectrum")
                continue

            def val(acc):
                m = re.search(rf'<cvParam[^>]*accession="{acc}"[^>]*>', b)
                v = _attr(m.group(0), "value") if m else None
                try:
                    return float(v)
                except (TypeError, ValueError):
                    return None
            t, lo, hi = val("MS:1000827"), val("MS:1000828"), val("MS:1000829")
            if t is None:
                t = val("MS:1000744")
            if t is None:
                out["checked"] -= 1
                continue
            lo, hi = t - (lo if lo is not None else 0.5), t + (hi if hi is not None else 0.5)
            if not (lo - slack <= mz <= hi + slack):
                out["outside"] += 1
                if len(out["examples"]) < 10:
                    out["examples"].append(f"{sid}: m/z {mz:.4f} outside isolation window {lo:.2f}-{hi:.2f}")
    return out


MZTAB_PRT_REQ = ["accession", "description", "taxid", "species", "database", "database_version", "search_engine",
                 "best_search_engine_score[1]", "ambiguity_members", "modifications"]
MZTAB_PSM_REQ = ["sequence", "PSM_ID", "accession", "unique", "database", "database_version", "search_engine",
                 "search_engine_score[1]", "modifications", "retention_time", "charge", "exp_mass_to_charge",
                 "calc_mass_to_charge", "spectra_ref", "pre", "post", "start", "end"]
MZTAB_PEP_REQ = ["sequence", "accession", "unique", "database", "database_version", "search_engine",
                 "best_search_engine_score[1]", "modifications", "retention_time", "retention_time_window", "charge",
                 "mass_to_charge", "spectra_ref"]


def validate_mztab(path) -> dict:
    """Check an mzTab 1.0 file: mandatory metadata for its mode/type, section headers, column counts, ms_runs."""
    p = Path(path)
    res = {"ok": False, "path": str(p), "version": "", "mode": "", "type": "", "n_psm": 0, "n_pep": 0, "n_prt": 0,
           "n_sml": 0, "ms_runs": [], "errors": [], "warnings": []}
    if not p.exists():
        res["errors"].append("file not found")
        return res
    mtd, headers, bad_rows, refs_bad = {}, {}, collections.Counter(), 0
    ms_run_used = set()
    psm_ids = set()
    with (gzip.open(p, "rt", errors="replace") if p.name.lower().endswith(".gz") else open(p, errors="replace")) as f:
        for ln, line in enumerate(f, 1):
            line = line.rstrip("\r\n")
            if not line.strip():
                continue
            parts = line.split("\t")
            pre = parts[0]
            if pre == "MTD":
                if len(parts) < 3:
                    res["errors"].append(f"line {ln}: MTD line without a value")
                    continue
                mtd[parts[1]] = parts[2]
            elif pre in ("PRH", "PEH", "PSH", "SMH"):
                sec = {"PRH": "PRT", "PEH": "PEP", "PSH": "PSM", "SMH": "SML"}[pre]
                if sec in headers:
                    res["errors"].append(f"line {ln}: second {pre} header")
                headers[sec] = parts[1:]
            elif pre in ("PRT", "PEP", "PSM", "SML"):
                h = headers.get(pre)
                if h is None:
                    res["errors"].append(f"line {ln}: {pre} row before its header")
                    headers[pre] = []
                    continue
                if len(parts) - 1 != len(h):
                    bad_rows[pre] += 1
                    if bad_rows[pre] == 1:
                        res["errors"].append(f"line {ln}: {pre} row has {len(parts) - 1} columns, header has {len(h)}")
                res["n_" + pre.lower()] += 1
                if pre in ("PSM", "PEP") and "spectra_ref" in h and len(parts) - 1 == len(h):
                    ref = parts[1 + h.index("spectra_ref")]
                    if ref != "null":
                        for one in ref.split("|"):
                            m = re.match(r"ms_run\[(\d+)\]:(.+)", one)
                            if not m:
                                refs_bad += 1
                            else:
                                ms_run_used.add(int(m.group(1)))
                if pre == "PSM" and "PSM_ID" in h and len(parts) - 1 == len(h):
                    psm_ids.add(parts[1 + h.index("PSM_ID")])
            elif pre == "COM":
                continue
            else:
                res["errors"].append(f"line {ln}: unknown line prefix '{pre[:10]}'")
                if len(res["errors"]) > 50:
                    break
    res["version"] = mtd.get("mzTab-version", "")
    res["mode"] = mtd.get("mzTab-mode", "")
    res["type"] = mtd.get("mzTab-type", "")
    if res["version"] != "1.0.0":
        res["errors"].append(f"mzTab-version is '{res['version']}', expected 1.0.0")
    if res["mode"] not in ("Summary", "Complete"):
        res["errors"].append(f"mzTab-mode must be Summary or Complete (is '{res['mode']}')")
    if res["type"] not in ("Identification", "Quantification"):
        res["errors"].append(f"mzTab-type must be Identification or Quantification (is '{res['type']}')")
    runs = sorted({int(m.group(1)) for k in mtd for m in [re.match(r"ms_run\[(\d+)\]-", k)] if m})
    res["ms_runs"] = [{"index": i, "location": mtd.get(f"ms_run[{i}]-location", ""),
                       "format": mtd.get(f"ms_run[{i}]-format", ""), "id_format": mtd.get(f"ms_run[{i}]-id_format", "")}
                      for i in runs]
    need = ["description", "fixed_mod[1]", "variable_mod[1]"]
    if "PRT" in headers:
        need.append("protein_search_engine_score[1]")
    if "PSM" in headers:
        need.append("psm_search_engine_score[1]")
    if "PEP" in headers:
        need.append("peptide_search_engine_score[1]")
    if res["mode"] == "Complete":
        need.append("software[1]")
    if not runs:
        res["errors"].append("no ms_run[1]-location in the metadata")
    for i in runs:
        need.append(f"ms_run[{i}]-location")
        if res["mode"] == "Complete" and mtd.get(f"ms_run[{i}]-location", "null") != "null":
            need += [f"ms_run[{i}]-format", f"ms_run[{i}]-id_format"]
    for k in need:
        if not mtd.get(k):
            res["errors"].append(f"mandatory metadata '{k}' is missing")
    for i in ms_run_used:
        if i not in runs:
            res["errors"].append(f"spectra_ref uses ms_run[{i}], which is not defined")
    if refs_bad:
        res["errors"].append(f"{refs_bad} spectra_ref value(s) are not 'ms_run[n]:id'")
    req = {"PRT": MZTAB_PRT_REQ, "PSM": MZTAB_PSM_REQ, "PEP": MZTAB_PEP_REQ}
    for sec, cols in req.items():
        if sec in headers:
            miss = [c for c in cols if c not in headers[sec]]
            if res["mode"] == "Complete" and sec == "PRT" and res["type"] == "Identification":
                miss += [f"{c}_ms_run[{i}]" for i in runs for c in ("num_psms", "num_peptides_distinct",
                                                                    "num_peptides_unique")
                         if f"{c}_ms_run[{i}]" not in headers[sec]]
            if miss:
                res["errors"].append(f"{sec} section is missing column(s): {', '.join(miss[:8])}")
    if not any(headers.get(s) is not None for s in ("PRT", "PEP", "PSM", "SML")):
        res["errors"].append("no PRT, PEP, PSM or SML section")
    for loc in (r["location"] for r in res["ms_runs"]):
        if loc and loc != "null" and not re.match(r"^[a-zA-Z][a-zA-Z0-9+.-]*:", loc):
            res["warnings"].append(f"ms_run location '{loc}' is not a URI (expected e.g. file://name.mzML)")
    for sec, n in bad_rows.items():
        if n > 1:
            res["errors"].append(f"{n} {sec} rows have the wrong number of columns")
    res["n_psm_ids"] = len(psm_ids)
    res["ok"] = not res["errors"]
    return res


FASTA_OK = set("ABCDEFGHIJKLMNOPQRSTUVWXYZ*")
DECOY_RE = re.compile(r"^(rev_|decoy_|xxx_|reverse_|##)|_(rev|reversed|decoy)$", re.I)


def validate_fasta(path) -> dict:
    """Count sequences, find duplicate accessions, characters outside the amino-acid alphabet, and decoys."""
    p = Path(path)
    res = {"ok": False, "path": str(p), "n_sequences": 0, "n_residues": 0, "duplicate_accessions": [],
           "n_duplicate_accessions": 0, "invalid_chars": {}, "decoys_present": False, "n_decoys": 0,
           "empty_sequences": 0, "errors": [], "warnings": []}
    if not p.exists():
        res["errors"].append("file not found")
        return res
    seen, dups = set(), []
    bad = collections.Counter()
    bad_where = {}
    cur, cur_len, first = None, 0, True
    with (gzip.open(p, "rt", errors="replace") if p.name.lower().endswith(".gz") else open(p, errors="replace")) as f:
        for ln, line in enumerate(f, 1):
            line = line.rstrip("\r\n")
            if not line.strip():
                continue
            if first:
                first = False
                if not line.startswith(">"):
                    res["errors"].append("not a FASTA file: the first line does not start with '>'")
                    return res
            if line.startswith(">"):
                if cur is not None and cur_len == 0:
                    res["empty_sequences"] += 1
                acc = line[1:].strip().split()[0] if line[1:].strip() else ""
                if not acc:
                    res["errors"].append(f"line {ln}: header without an accession")
                if acc in seen:
                    dups.append(acc)
                seen.add(acc)
                if DECOY_RE.search(acc):
                    res["n_decoys"] += 1
                res["n_sequences"] += 1
                cur, cur_len = acc, 0
            else:
                s = line.strip()
                cur_len += len(s)
                res["n_residues"] += len(s)
                for ch in set(s):
                    if ch.upper() not in FASTA_OK:
                        bad[ch] += s.count(ch)
                        bad_where.setdefault(ch, cur)
    if cur is not None and cur_len == 0:
        res["empty_sequences"] += 1
    res["n_duplicate_accessions"] = len(dups)
    res["duplicate_accessions"] = dups[:20]
    res["invalid_chars"] = {ch: {"count": n, "first_in": bad_where[ch]} for ch, n in bad.most_common(20)}
    res["decoys_present"] = res["n_decoys"] > 0
    if not res["n_sequences"]:
        res["errors"].append("no sequences")
    if dups:
        res["warnings"].append(f"{len(dups)} duplicate accession(s), e.g. {dups[0]}")
    if bad:
        res["warnings"].append("characters outside the amino-acid alphabet: "
                               + ", ".join(repr(c) for c in list(res["invalid_chars"])[:10]))
    if res["empty_sequences"]:
        res["warnings"].append(f"{res['empty_sequences']} entr(y/ies) without a sequence")
    if res["decoys_present"]:
        res["warnings"].append(f"{res['n_decoys']} decoy entries (REV_/DECOY_ style) are in the database")
    res["ok"] = not res["errors"]
    return res


# ====================================================================================== zip a vendor folder
def zip_folder(folder, out_zip, job=None) -> Path:
    """Zip a Bruker .d or Waters .raw folder (stored, no compression; ZIP64) with byte progress; the zip contains
    the folder itself (X.d/...)."""
    folder, out_zip = Path(folder), Path(out_zip)
    if not folder.is_dir():
        raise UserFacingError(f"{folder} is not a folder.")
    files = sorted(f for f in folder.rglob("*") if f.is_file() and f.name != ".DS_Store")
    total = sum(f.stat().st_size for f in files) or 1
    out_zip.parent.mkdir(parents=True, exist_ok=True)
    if shutil.disk_usage(out_zip.parent).free < total * 1.02 + (1 << 26):
        raise UserFacingError(f"Not enough free disk space to zip {folder.name} ({_gb(total)} needed).")
    tmp = out_zip.with_name(f".{out_zip.name}.partial")
    done, last = 0, 0.0
    try:
        with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_STORED, allowZip64=True) as z:
            for f in files:
                _check(job)
                arc = f"{folder.name}/{f.relative_to(folder).as_posix()}"
                zi = zipfile.ZipInfo.from_file(f, arc)
                zi.compress_type = zipfile.ZIP_STORED
                with open(f, "rb") as src, z.open(zi, "w", force_zip64=True) as dst:
                    while True:
                        b = src.read(1 << 23)
                        if not b:
                            break
                        dst.write(b)
                        done += len(b)
                        if time.time() - last > 0.3:
                            last = time.time()
                            _prog(job, done / total, f"Zipping {folder.name}: {_gb(done)} of {_gb(total)}")
        os.replace(tmp, out_zip)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise
    _prog(job, 1.0, f"Wrote {out_zip.name}")
    return out_zip
