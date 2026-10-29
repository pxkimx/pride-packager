"""Regenerate the bundled controlled-vocabulary lists in server/data/vocab/ from the official sources.

Run from source/ with the app's venv (needs the internet; takes ~5 minutes, mostly the Swiss-Prot organism stream):

    "$HOME/Library/Application Support/PRIDEPackager/venv/bin/python" -I tests/build_vocab.py [--cache DIR] [--refresh-px-tool]

Sources (all official):
  instrument.json      PSI-MS CV           https://github.com/HUPO-PSI/psi-ms-CV  (psi-ms.obo)
  modification.json    Unimod              https://www.unimod.org/xml/unimod.xml
                       PSI-MOD             https://github.com/HUPO-PSI/psi-mod-CV (PSI-MOD.obo; Unimod xrefs give the mapping)
  experiment_type.json PRIDE CV            https://github.com/PRIDE-Archive/pride-ontology (pride_cv.obo)
  quantification.json  PRIDE CV            same
                       + the lists the PX Submission Tool itself offers (px_tool_lists.json, see below)
  species.json         UniProt taxonomy (= NEWT), NCBI taxonomy names (eutils), Swiss-Prot entry counts per organism,
                       PRIDE Archive organism facet (most used organisms in PRIDE)
  tissue.json          BRENDA Tissue Ontology  http://purl.obolibrary.org/obo/bto.obo
  cell_type.json       Cell Ontology           http://purl.obolibrary.org/obo/cl/cl-basic.obo
  disease.json         Human Disease Ontology  http://purl.obolibrary.org/obo/doid.obo

px_tool_lists.json holds the drop-down lists of the official PX Submission Tool (resources cv/*.cv inside
px-submission-tool-<version>.jar, from https://github.com/PRIDE-Archive/px-submission-tool/releases). It is kept in the
repository; --refresh-px-tool re-reads it from the latest release (streams ~135 MB, only the jar entry is read).
"""
from __future__ import annotations

import argparse
import datetime as dt
import io
import json
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "server" / "data" / "vocab"
UA = {"User-Agent": "PRIDE-Packager-vocab-builder/1.0 (local tool)"}

SRC = {
    "psi-ms.obo": "https://raw.githubusercontent.com/HUPO-PSI/psi-ms-CV/master/psi-ms.obo",
    "PSI-MOD.obo": "https://raw.githubusercontent.com/HUPO-PSI/psi-mod-CV/master/PSI-MOD.obo",
    "pride_cv.obo": "https://raw.githubusercontent.com/PRIDE-Archive/pride-ontology/master/pride_cv.obo",
    "unimod.xml": "https://www.unimod.org/xml/unimod.xml",
    "bto.obo": "http://purl.obolibrary.org/obo/bto.obo",
    "cl-basic.obo": "http://purl.obolibrary.org/obo/cl/cl-basic.obo",
    "doid.obo": "http://purl.obolibrary.org/obo/doid.obo",
}
PRIDE_FACETS = "https://www.ebi.ac.uk/pride/ws/archive/v3/facet/projects?facetPageSize=3000"
SWISSPROT_ORGS = "https://rest.uniprot.org/uniprotkb/stream?query=reviewed:true&fields=organism_id&format=tsv"
UNIPROT_TAX = "https://rest.uniprot.org/taxonomy/search"
NCBI_SUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
PX_RELEASE_API = "https://api.github.com/repos/PRIDE-Archive/px-submission-tool/releases/latest"

N_SWISSPROT_TOP = 1800          # most-annotated organisms in Swiss-Prot (popularity proxy)
EXTRA_TAXA = [                  # always included (verified ids)
    33034, 525919,              # Anaerococcus prevotii; A. prevotii DSM 20548 (= ATCC 9321)
    83333, 511145, 316407,      # E. coli K-12, K-12 MG1655, K-12 W3110
    224308, 83332, 208964, 93061, 160488, 272563, 85962, 99287, 100226, 243277, 171101,
    559292, 284812, 237561, 36329, 1773, 1423, 287, 1309, 1313, 573, 470, 1352, 1590, 1639,
    9823, 9615, 9685, 9940, 9986, 10029, 9541, 9483, 4081, 3847, 4558, 3880, 3055, 145481, 4896,
    2697049, 11676, 408170, 412755, 256318, 718289, 155900, 2, 2157, 2759, 10239, 48479,
]


# everyday names people type for the main model organisms (added as synonyms; never change the official name)
CURATED_SYNONYMS = {
    9606: ["human", "man"], 10090: ["mouse", "mice"], 10116: ["rat"], 4932: ["yeast", "budding yeast"],
    559292: ["yeast", "budding yeast", "S288C"], 4896: ["fission yeast"], 284812: ["fission yeast"],
    3702: ["arabidopsis", "thale cress"], 7955: ["zebrafish"], 7227: ["fly", "fruit fly", "drosophila"],
    6239: ["worm", "nematode", "C. elegans"], 562: ["E. coli"], 83333: ["E. coli K-12", "E. coli K12"],
    511145: ["E. coli MG1655"], 9913: ["cow", "cattle"], 9823: ["pig"], 9031: ["chicken"], 8355: ["frog"],
    9544: ["rhesus monkey"], 4530: ["rice"], 4577: ["maize", "corn"], 4565: ["wheat"],
}

# wording used by the PX summary-file spec 2.2.1 / common usage for PRIDE CV terms (added as synonyms only)
CURATED_PRIDE_SYNONYMS = {
    "PRIDE:0000436": ["Spectral counting", "spectral count"],
    "PRIDE:0000312": ["label-free quantification", "LFQ", "label free sample"],
    "PRIDE:0000425": ["MS1 intensity", "LFQ intensity"],
    "PRIDE:0000530": ["iTRAQ"],
    "PRIDE:0000627": ["DDA"], "PRIDE:0000450": ["DIA"], "PRIDE:0000629": ["PRM"], "PRIDE:0000630": ["SRM", "MRM"],
}

# ---------------------------------------------------------------- downloading
def fetch(url: str, dest: Path, refresh: bool = False, data: bytes | None = None, timeout: int = 600) -> Path:
    if dest.exists() and dest.stat().st_size > 0 and not refresh:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    print(f"  downloading {url}", flush=True)
    req = urllib.request.Request(url, data=data, headers=UA)
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r, open(dest.with_suffix(".part"), "wb") as f:
                while True:
                    b = r.read(1 << 20)
                    if not b:
                        break
                    f.write(b)
            dest.with_suffix(".part").replace(dest)
            return dest
        except Exception as e:  # noqa: BLE001
            if attempt == 2:
                raise
            print(f"    retry ({e})", flush=True)
            time.sleep(3)
    return dest


def get_json(url: str, params: dict | None = None, timeout: int = 120):
    if params:
        url = url + "?" + urllib.parse.urlencode(params)
    for attempt in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
                return json.loads(r.read())
        except Exception as e:  # noqa: BLE001
            if attempt == 3:
                raise
            print(f"    retry ({e})", flush=True)
            time.sleep(2 + 3 * attempt)


# ---------------------------------------------------------------- OBO parsing
_SYN = re.compile(r'^"((?:[^"\\]|\\.)*)"\s+(EXACT|RELATED|BROAD|NARROW)')


def parse_obo(path: Path) -> tuple[dict, dict]:
    """Return (header, {id: term}). A term: id, name, synonyms [(text, scope)], is_a [ids], obsolete, xref [..], ..."""
    header: dict = {}
    terms: dict = {}
    cur = None
    in_term = False
    with open(path, encoding="utf-8") as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if line.startswith("["):
                in_term = line.strip() == "[Term]"
                cur = {"synonyms": [], "is_a": [], "xref": [], "replaced_by": [], "subset": [], "obsolete": False} \
                    if in_term else None
                continue
            if not line or line.startswith("!"):
                continue
            key, _, val = line.partition(": ")
            if cur is None:
                if not in_term and not terms:
                    header.setdefault(key, val)
                continue
            if key == "id":
                cur["id"] = val.strip()
                terms[cur["id"]] = cur
            elif key == "name":
                cur["name"] = val.strip()
            elif key == "synonym":
                m = _SYN.match(val)
                if m:
                    cur["synonyms"].append((m.group(1).replace('\\"', '"'), m.group(2)))
            elif key == "is_a":
                cur["is_a"].append(val.split(" ")[0].strip())
            elif key == "is_obsolete":
                cur["obsolete"] = val.strip() == "true"
            elif key == "xref":
                cur["xref"].append(val.strip())
            elif key == "replaced_by":
                cur["replaced_by"].append(val.strip())
            elif key == "subset":
                cur["subset"].append(val.strip())
            elif key == "def":
                cur["def"] = val
    return header, terms


def obo_version(header: dict) -> str:
    return header.get("data-version") or header.get("date") or ""


def children_map(terms: dict) -> dict:
    ch = defaultdict(list)
    for t in terms.values():
        for p in t["is_a"]:
            ch[p].append(t["id"])
    return ch


def descendants(root: str, ch: dict) -> list[str]:
    seen, stack, out = {root}, [root], []
    while stack:
        for c in ch.get(stack.pop(), []):
            if c not in seen:
                seen.add(c)
                out.append(c)
                stack.append(c)
    return out


def syns(t: dict, scopes=("EXACT", "RELATED"), limit: int = 12) -> list[str]:
    out = []
    for s, sc in t["synonyms"]:
        if sc in scopes and s and s != t.get("name") and s not in out:
            out.append(s)
    return out[:limit]


def row(cv, acc, name, label=None, synonyms=None, extra=None) -> dict:
    return {"cv": cv, "accession": acc, "name": name, "label": label or name, "synonyms": synonyms or [],
            "extra": extra or {}}


# ---------------------------------------------------------------- PX Submission Tool lists
def refresh_px_tool(dest: Path) -> None:
    """Read cv/*.cv from the jar inside the latest PX Submission Tool release zip (HTTP range reads)."""
    rel = get_json(PX_RELEASE_API)
    asset = next(a for a in rel["assets"] if a["name"].endswith(".zip") and "latest" not in a["name"])
    url, version = asset["browser_download_url"], rel["tag_name"].lstrip("v")

    class RangeFile(io.RawIOBase):
        def __init__(self, u):
            r = urllib.request.urlopen(urllib.request.Request(u, method="HEAD", headers=UA), timeout=60)
            self.u, self.size, self.pos = r.geturl(), int(r.headers["Content-Length"]), 0

        def seekable(self): return True
        def readable(self): return True
        def tell(self): return self.pos

        def seek(self, off, whence=0):
            self.pos = off if whence == 0 else self.pos + off if whence == 1 else self.size + off
            return self.pos

        def readinto(self, b):
            if self.pos >= self.size or not len(b):
                return 0
            end = min(self.size, self.pos + len(b)) - 1
            req = urllib.request.Request(self.u, headers={**UA, "Range": f"bytes={self.pos}-{end}"})
            d = urllib.request.urlopen(req, timeout=300).read()
            b[:len(d)] = d
            self.pos += len(d)
            return len(d)

    outer = zipfile.ZipFile(io.BufferedReader(RangeFile(url), buffer_size=1 << 20))
    jar_name = next(n for n in outer.namelist() if n.endswith(".jar") and "px-submission-tool" in n)
    print(f"  streaming {jar_name} from {url}", flush=True)
    buf = io.BytesIO(outer.read(jar_name))
    jar = zipfile.ZipFile(buf)
    lists = {}
    for n in jar.namelist():
        if n.startswith("cv/") and n.endswith(".cv"):
            rows = []
            for line in jar.read(n).decode("utf-8", "replace").splitlines():
                parts = line.split("\t")
                if len(parts) >= 3 and parts[0].strip():
                    rows.append([p.strip() for p in parts[:4]] + [""] * (4 - len(parts[:4])))
            lists[n[3:-3]] = rows
    obj = {"source": url, "tool_version": version, "extracted": dt.date.today().isoformat(),
           "format": "cv label, accession, name written to submission.px, label shown in the tool", "lists": lists}
    dest.write_text(json.dumps(obj, indent=1, ensure_ascii=False))


def load_px_tool() -> dict:
    p = OUT / "px_tool_lists.json"
    if not p.exists():
        sys.exit("px_tool_lists.json missing: run with --refresh-px-tool")
    return json.loads(p.read_text())


# ---------------------------------------------------------------- facets from PRIDE (popularity)
def pride_facets(cache: Path) -> dict:
    p = fetch(PRIDE_FACETS, cache / "pride_facets.json")
    d = json.loads(p.read_text())
    return {k: {n.lower(): c for n, c in v.items()} for k, v in d.items() if isinstance(v, dict)}


# ---------------------------------------------------------------- instruments
def build_instruments(cache: Path, px: dict, facets: dict) -> tuple[list, str]:
    header, terms = parse_obo(fetch(SRC["psi-ms.obo"], cache / "psi-ms.obo"))
    ch = children_map(terms)
    root = "MS:1000031"
    tree = set(descendants(root, ch))
    tops = set(ch[root])
    pxl = {r[1]: r for r in px["lists"].get("instrument", [])}
    pop = facets.get("instruments", {})

    def vendor_of(tid):
        seen, stack = set(), [tid]
        while stack:
            x = stack.pop()
            if x in tops:
                return terms[x]["name"]
            for p in terms.get(x, {}).get("is_a", []):
                if p in tree or p == root:
                    if p == root:
                        return terms[x]["name"] if x in tops else ""
                    if p not in seen:
                        seen.add(p)
                        stack.append(p)
        return ""

    out = [row("MS", root, "instrument model", "instrument model (other / not in the list)",
               ["custom instrument"], {"category": True, "custom": True,
                                       "note": "Write the real model name in the value field."})]
    for tid in sorted(tree):
        t = terms[tid]
        if t["obsolete"] or "name" not in t:
            continue
        vend = vendor_of(tid)
        vend_clean = re.sub(r"\s*instrument model$", "", vend).strip()
        parents = [terms[p]["name"] for p in t["is_a"] if p in tree]
        category = bool(ch.get(tid)) and all(c in tree for c in ch[tid]) or t["name"].endswith(("instrument model", " series"))
        extra = {"vendor": vend_clean, "parent": parents[0] if parents else "", "category": category}
        if tid in pxl:
            extra["px_tool"] = True
        if t["name"].lower() in pop:
            extra["pride_projects"] = pop[t["name"].lower()]
        label = pxl[tid][3] if tid in pxl and pxl[tid][3] else t["name"]
        out.append(row("MS", tid, t["name"], label, syns(t), extra))
    for cv, acc, name, label in px["lists"].get("instrument", []):
        if cv == "PRIDE":
            out.append(row(cv, acc, name, label or name, [], {"px_tool": True, "vendor": "", "category": False,
                                                                "affinity": True}))
    return out, obo_version(header)


# ---------------------------------------------------------------- modifications
def build_modifications(cache: Path, px: dict) -> tuple[list, dict]:
    xml_path = fetch(SRC["unimod.xml"], cache / "unimod.xml")
    ns = {"u": "http://www.unimod.org/xmlns/schema/unimod_2"}
    tree = ET.parse(xml_path)
    rootel = tree.getroot()
    unimods = {}
    last_change = max((m.get("date_time_modified") or "") for m in rootel.iterfind("u:modifications/u:mod", ns))
    uversion = f"schema {rootel.get('majorVersion', '')}.{rootel.get('minorVersion', '')}, latest record {last_change}"
    for m in rootel.iterfind("u:modifications/u:mod", ns):
        rid = int(m.get("record_id"))
        delta = m.find("u:delta", ns)
        sites = []
        for s in m.iterfind("u:specificity", ns):
            sites.append({"site": s.get("site"), "position": s.get("position"),
                          "classification": s.get("classification"), "hidden": s.get("hidden") == "1"})
        alts = [a.text.strip() for a in m.iterfind("u:alt_name", ns) if a.text and a.text.strip()]
        unimods[rid] = {"title": m.get("title"), "full_name": m.get("full_name") or "",
                        "mono": float(delta.get("mono_mass")) if delta is not None else None,
                        "composition": delta.get("composition") if delta is not None else "",
                        "sites": sites, "alts": alts}

    mheader, mterms = parse_obo(fetch(SRC["PSI-MOD.obo"], cache / "PSI-MOD.obo"))
    pxmods = {r[1]: r for r in px["lists"].get("modification", [])}

    def xref(t, key):
        vals = []
        for x in t["xref"]:
            k, _, v = x.partition(":")
            if k.strip() == key:
                m = re.search(r'"([^"]*)"', v)
                if m:
                    vals.append(m.group(1))
        return vals

    ch = children_map(mterms)
    # unimod id -> key -> list of candidate MOD ids
    cand = defaultdict(lambda: defaultdict(list))
    modinfo = {}
    for tid, t in mterms.items():
        if not tid.startswith("MOD:") or t["obsolete"] or "name" not in t:
            continue
        um = [int(u.split(":")[1]) for u in xref(t, "Unimod") if re.fullmatch(r"Unimod:\d+", u)]
        origin = (xref(t, "Origin") or [""])[0]
        termspec = (xref(t, "TermSpec") or ["none"])[0]
        diff = (xref(t, "DiffMono") or [""])[0]
        modinfo[tid] = {"unimod": um, "origin": origin, "termspec": termspec, "diff_mono": diff}
        for u in um:
            key = origin if re.fullmatch(r"[A-Z]", origin or "") and origin != "X" else "*"
            if termspec in ("N-term", "C-term"):
                key = f"{key}@{termspec}"
            cand[u][key].append(tid)

    def pick(ids):
        def score(i):
            t = mterms[i]
            n_desc = len([c for c in ch.get(i, []) if c in ids])
            return (0 if i in pxmods else 1, -n_desc, 0 if "PSI-MOD-slim" in t["subset"] else 1, i)
        return sorted(ids, key=score)[0]

    mapping = {u: {k: pick(v) for k, v in keys.items()} for u, keys in cand.items()}

    out = [row("PRIDE", "PRIDE:0000398", "No PTMs are included in the dataset", "No PTMs",
               ["no modifications", "none", "unmodified"], {"px_tool": True, "no_ptm": True})]
    for rid in sorted(unimods):
        u = unimods[rid]
        psimod = {k: {"accession": v, "name": mterms[v]["name"]} for k, v in sorted(mapping.get(rid, {}).items())}
        syn = [s for s in [u["full_name"]] + u["alts"] if s and s != u["title"]]
        label = f"{u['title']} ({u['full_name']})" if u["full_name"] and u["full_name"] != u["title"] else u["title"]
        out.append(row("UNIMOD", f"UNIMOD:{rid}", u["title"], label, syn[:12],
                       {"mono_mass": u["mono"], "composition": u["composition"], "sites": u["sites"],
                        "psimod": psimod}))
    for tid in sorted(modinfo):
        t, info = mterms[tid], modinfo[tid]
        extra = {"origin": info["origin"], "termspec": info["termspec"], "diff_mono": info["diff_mono"],
                 "unimod": [f"UNIMOD:{u}" for u in info["unimod"]]}
        label = t["name"]
        if tid in pxmods:
            extra["px_tool"] = True
            if pxmods[tid][2] != t["name"]:
                extra["px_name"] = pxmods[tid][2]
            label = f"{pxmods[tid][3]} ({t['name']})" if pxmods[tid][3] and pxmods[tid][3] != t["name"] else t["name"]
        out.append(row("MOD", tid, t["name"], label, syns(t, ("EXACT", "RELATED"), 10), extra))
    return out, {"unimod": uversion, "psi-mod": obo_version(mheader)}


# ---------------------------------------------------------------- PRIDE CV based lists
def build_pride_lists(cache: Path, px: dict) -> tuple[list, list, str]:
    header, terms = parse_obo(fetch(SRC["pride_cv.obo"], cache / "pride_cv.obo"))
    ch = children_map(terms)

    def entry(cv, acc, name, label, px_flag):
        t = terms.get(acc)
        extra = {"px_tool": px_flag}
        if t:
            if t["obsolete"]:
                extra["obsolete"] = True
                if t["replaced_by"]:
                    extra["replaced_by"] = t["replaced_by"][0]
            if t.get("name") and t["name"] != name:
                extra["ontology_name"] = t["name"]
        syn = syns(t) if t else []
        for x in CURATED_PRIDE_SYNONYMS.get(acc, []):
            if x not in syn and x != name:
                syn.append(x)
        return row(cv, acc, name, label or name, syn, extra)

    exp, seen, names = [], set(), set()
    for cv, acc, name, label in px["lists"]["msmethod"]:
        e = entry(cv, acc, name, label, True)
        exp.append(e)
        seen.add(acc)
        if "ontology_name" not in e["extra"]:   # the tool's accession really means this name in the PRIDE CV
            names.add(name.lower())
        elif not e["extra"].get("obsolete"):
            e["extra"]["note"] = (f"The PX Submission Tool writes {acc} for this, but in the PRIDE CV {acc} is "
                                  f"'{e['extra']['ontology_name']}'.")
    skip = {"PRIDE:0000426", "PRIDE:0000457", "PRIDE:0000659", "PRIDE:0001011", "PRIDE:0001012"}  # roots, MIxS fields
    for root in ("PRIDE:0000457", "PRIDE:0000659", "PRIDE:0000428", "PRIDE:0000426"):
        for acc in [root] + descendants(root, ch):
            t = terms.get(acc)
            if not t or acc in seen or acc in skip or t["obsolete"] or "name" not in t:
                continue
            seen.add(acc)
            if t["name"].lower() in names:      # same name as a term the PX tool offers: keep the tool's one only
                continue
            exp.append(entry("PRIDE", acc, t["name"], t["name"], False))

    quant, seen = [], set()
    for cv, acc, name, label in px["lists"]["quantification"]:
        quant.append(entry(cv, acc, name, label, True))
        seen.add(acc)
    for root in ("PRIDE:0000307", "PRIDE:0000514"):
        for acc in descendants(root, ch):
            t = terms.get(acc)
            if not t or acc in seen or t["obsolete"] or "name" not in t:
                continue
            if root == "PRIDE:0000514" and acc != "PRIDE:0000530":
                continue        # labels: only the iTRAQ replacement is useful as a quantification method
            if re.fullmatch(r"(TMT|ITRAQ|MTRAQ|DIMETHYL|ICPL)\d+[NCD]{0,2}", t["name"]) or re.search(r"\b(heavy|light|medium)\b", t["name"]):
                continue        # single reagent channels (TMT126, SILAC heavy ...) are labels, not methods
            seen.add(acc)
            quant.append(entry("PRIDE", acc, t["name"], t["name"], False))
    return exp, quant, obo_version(header)


# ---------------------------------------------------------------- tissue / cell type / disease
def build_obo_list(cache: Path, key: str, prefix: str, cv: str, px_rows: list, facet: dict,
                   skip=()) -> tuple[list, str]:
    header, terms = parse_obo(fetch(SRC[key], cache / key))
    pxacc = {r[1] for r in px_rows}
    out = []
    for tid, t in terms.items():
        if not tid.startswith(prefix + ":") or t["obsolete"] or "name" not in t:
            continue
        extra = {}
        if tid in pxacc:
            extra["px_tool"] = True
        if t["name"].lower() in facet:
            extra["pride_projects"] = facet[t["name"].lower()]
        out.append(row(cv, tid, t["name"], t["name"], syns(t, ("EXACT", "RELATED"), 10), extra))
    out.sort(key=lambda r: r["accession"])
    have = {r["accession"] for r in out}
    for pcv, acc, name, label in px_rows:
        # the PX tool still offers a few terms that are obsolete / gone from the current ontology: keep them
        # (the tool writes them) but flag them so they sort last and the UI can warn
        if pcv != cv or acc in have or acc in skip:
            continue
        t = terms.get(acc)
        extra = {"px_tool": True, "obsolete": True,
                 "note": f"Offered by the PX Submission Tool, but {'obsolete in' if t else 'not in'} the current "
                         f"{prefix} ({obo_version(header)})."}
        if t and t["replaced_by"]:
            extra["replaced_by"] = t["replaced_by"][0]
        out.append(row(cv, acc, name, label or name, syns(t, ("EXACT",), 5) if t else [], extra))
    return out, obo_version(header)


# ---------------------------------------------------------------- species
def _latin_like(common: str, sci: str, synonyms: list) -> bool:
    if not common or common.lower() == sci.lower():
        return True
    if common in synonyms:
        return True
    sw, cw = sci.split(), common.split()
    return len(sw) >= 2 and len(cw) >= 2 and cw[-1].lower() == sw[1].lower() and cw[0][:1].isupper()


def _abbrev(name: str) -> str:
    w = name.split()
    if len(w) >= 2 and w[0][:1].isupper() and w[1][:1].islower():
        return f"{w[0][0]}. {' '.join(w[1:])}"
    return ""


def build_species(cache: Path, px: dict, facets: dict) -> tuple[list, dict]:
    sp_path = fetch(SWISSPROT_ORGS, cache / "swissprot_organism_ids.tsv")
    counts: dict[int, int] = defaultdict(int)
    with open(sp_path) as fh:
        next(fh, None)
        for line in fh:
            s = line.strip()
            if s.isdigit():
                counts[int(s)] += 1
    top = [t for t, _ in sorted(counts.items(), key=lambda kv: -kv[1])[:N_SWISSPROT_TOP]]
    pxrows = {int(r[1]): r for r in px["lists"]["species"]}
    org_facet = facets.get("organisms", {})

    # resolve PRIDE facet organism names -> taxid via UniProt taxonomy
    facet_ids: dict[int, int] = {}
    fcache = cache / "facet_taxa.json"
    resolved = json.loads(fcache.read_text()) if fcache.exists() else {}
    for fname, n in org_facet.items():
        if fname not in resolved:
            base = re.split(r" \(", fname)[0]
            try:
                d = get_json(UNIPROT_TAX, {"query": f'scientific:"{base}"', "fields": "id,scientific_name,common_name",
                                           "format": "json", "size": 25})
            except Exception:  # noqa: BLE001
                continue
            best = None
            for r in d.get("results", []):
                sci, com = r.get("scientificName") or "", r.get("commonName") or ""
                forms = {sci.lower(), f"{sci} ({com})".lower() if com else sci.lower()}
                if fname in forms or fname.startswith(sci.lower() + " (") and best is None:
                    best = r["taxonId"]
                    if fname in forms:
                        break
            resolved[fname] = best
            time.sleep(0.1)
        if resolved.get(fname):
            facet_ids[int(resolved[fname])] = facet_ids.get(int(resolved[fname]), 0) + n
    fcache.write_text(json.dumps(resolved, indent=0))

    ids = list(dict.fromkeys(list(pxrows) + list(facet_ids) + EXTRA_TAXA + top))

    # UniProt taxonomy records (names = NEWT style)
    tcache = cache / "uniprot_taxa.json"
    info = {int(k): v for k, v in (json.loads(tcache.read_text()) if tcache.exists() else {}).items()}

    def fetch_uniprot(batch):
        q = " OR ".join(f"tax_id:{i}" for i in batch)
        d = get_json(UNIPROT_TAX, {"query": q, "fields": "id,scientific_name,common_name,synonyms,other_names,rank,"
                                   "parent,statistics,mnemonic", "format": "json", "size": 500})
        for r in d.get("results", []):
            r.pop("lineage", None)
            info[int(r["taxonId"])] = r

    todo = [i for i in ids if i not in info]
    for k in range(0, len(todo), 100):
        fetch_uniprot(todo[k:k + 100])
        time.sleep(0.2)
    # add the parent species of strains / sub-species so both levels can be picked
    parents = []
    for i in ids:
        r = info.get(i)
        if r and r.get("rank") not in ("species", "genus") and r.get("parent", {}).get("taxonId"):
            parents.append(int(r["parent"]["taxonId"]))
    extra_ids = [p for p in dict.fromkeys(parents) if p not in info]
    for k in range(0, len(extra_ids), 100):
        fetch_uniprot(extra_ids[k:k + 100])
        time.sleep(0.2)
    ids = list(dict.fromkeys(ids + [p for p in parents if p in info]))
    tcache.write_text(json.dumps(info))

    # NCBI scientific names (= OLS NCBITaxon labels; used for SDRF characteristics[organism])
    ncache = cache / "ncbi_names.json"
    ncbi = {int(k): v for k, v in (json.loads(ncache.read_text()) if ncache.exists() else {}).items()}
    todo = [i for i in ids if i not in ncbi]
    for k in range(0, len(todo), 200):
        batch = todo[k:k + 200]
        body = urllib.parse.urlencode({"db": "taxonomy", "id": ",".join(map(str, batch)), "retmode": "json"}).encode()
        for attempt in range(4):
            try:
                req = urllib.request.Request(NCBI_SUMMARY, data=body, headers=UA)
                with urllib.request.urlopen(req, timeout=120) as r:
                    d = json.loads(r.read())["result"]
                break
            except Exception as e:  # noqa: BLE001
                if attempt == 3:
                    raise
                print(f"    retry ncbi ({e})", flush=True)
                time.sleep(3)
        for uid in d.get("uids", []):
            x = d[uid]
            ncbi[int(uid)] = {"name": x.get("scientificname", ""), "common": x.get("commonname", ""),
                              "genbank_common": x.get("genbankcommonname", ""), "rank": x.get("rank", "")}
        time.sleep(0.4)
    ncache.write_text(json.dumps(ncbi))

    out = []
    for i in ids:
        r = info.get(i)
        nc = ncbi.get(i, {})
        if not r or not r.get("scientificName"):
            # merged / retired in UniProt: keep it only if the PX tool lists it and NCBI still knows it
            if i not in pxrows:
                continue
            r = {"scientificName": nc.get("name") or pxrows[i][2], "rank": nc.get("rank", "")}
        sci, com = r["scientificName"], r.get("commonName") or ""
        usyn = r.get("synonyms") or []
        if i in pxrows:
            name, label = pxrows[i][2], pxrows[i][3] or pxrows[i][2]
        else:
            name = f"{sci} ({com})" if com and not _latin_like(com, sci, usyn) else sci
            label = name
        syn = []
        for s in [sci, nc.get("name", ""), com, nc.get("genbank_common", ""), nc.get("common", "")] + usyn + \
                [o for o in (r.get("otherNames") or []) if not re.search(r"\b1[789]\d\d\b|\b20\d\d\b", o)][:6]:
            if s and s != name and s not in syn:
                syn.append(s)
        for s in CURATED_SYNONYMS.get(i, []):
            if s != name and s not in syn:
                syn.insert(0, s)
        for s in (sci, nc.get("name", "")):
            a = _abbrev(s)
            if a and a not in syn:
                syn.append(a)
        extra = {"rank": r.get("rank", ""), "parent": (r.get("parent") or {}).get("taxonId"),
                 "ncbi_name": nc.get("name") or sci, "swissprot": counts.get(i, 0)}
        if r.get("mnemonic"):
            extra["mnemonic"] = r["mnemonic"]
        if i in pxrows:
            extra["px_tool"] = True
        if i in facet_ids:
            extra["pride_projects"] = facet_ids[i]
        out.append(row("NEWT", str(i), name, label, syn[:16], extra))
    release = ""
    try:
        req = urllib.request.Request(UNIPROT_TAX + "?query=tax_id:9606&size=1&format=tsv", headers=UA)
        with urllib.request.urlopen(req, timeout=60) as r:
            release = r.headers.get("X-UniProt-Release", "")
    except Exception:  # noqa: BLE001
        pass
    return out, {"uniprot_release": release, "n_swissprot_top": N_SWISSPROT_TOP}


# ---------------------------------------------------------------- main
def write(kind: str, terms: list, meta: dict) -> None:
    obj = {"kind": kind, "built": dt.date.today().isoformat(), **meta, "count": len(terms), "terms": terms}
    (OUT / f"{kind}.json").write_text(json.dumps(obj, ensure_ascii=False, separators=(",", ":")))
    print(f"  {kind}: {len(terms)} terms", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cache", default=str(Path.home() / "Library" / "Caches" / "PRIDEPackager" / "vocab-src"),
                    help="where downloaded source files are kept (re-used on the next run)")
    ap.add_argument("--refresh", action="store_true", help="download the sources again even if cached")
    ap.add_argument("--refresh-px-tool", action="store_true", help="re-read the PX Submission Tool's lists")
    ap.add_argument("--only", nargs="*", help="build only these kinds")
    a = ap.parse_args()
    cache = Path(a.cache)
    cache.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    if a.refresh:
        for f in list(SRC) + ["pride_facets.json", "swissprot_organism_ids.tsv"]:
            (cache / f).unlink(missing_ok=True)
    if a.refresh_px_tool or not (OUT / "px_tool_lists.json").exists():
        refresh_px_tool(OUT / "px_tool_lists.json")
    px = load_px_tool()
    want = set(a.only or ["instrument", "modification", "experiment_type", "quantification", "species", "tissue",
                          "cell_type", "disease"])
    facets = pride_facets(cache)
    sources = json.loads((OUT / "sources.json").read_text()) if (OUT / "sources.json").exists() else {}
    today = dt.date.today().isoformat()
    pxmeta = {"px_tool_version": px["tool_version"], "px_tool_source": px["source"]}

    if "instrument" in want:
        t, v = build_instruments(cache, px, facets)
        write("instrument", t, {"source": SRC["psi-ms.obo"], "version": v, **pxmeta})
        sources["instrument"] = {"psi-ms": v, "url": SRC["psi-ms.obo"], "downloaded": today, "count": len(t)}
    if "modification" in want:
        t, v = build_modifications(cache, px)
        write("modification", t, {"source": [SRC["unimod.xml"], SRC["PSI-MOD.obo"]], "version": v, **pxmeta})
        sources["modification"] = {**v, "url": [SRC["unimod.xml"], SRC["PSI-MOD.obo"]], "downloaded": today,
                                   "count": len(t)}
    if want & {"experiment_type", "quantification"}:
        e, q, v = build_pride_lists(cache, px)
        write("experiment_type", e, {"source": SRC["pride_cv.obo"], "version": v, **pxmeta})
        write("quantification", q, {"source": SRC["pride_cv.obo"], "version": v, **pxmeta})
        sources["experiment_type"] = {"pride_cv": v, "url": SRC["pride_cv.obo"], "downloaded": today, "count": len(e)}
        sources["quantification"] = {"pride_cv": v, "url": SRC["pride_cv.obo"], "downloaded": today, "count": len(q)}
    if "tissue" in want:
        t, v = build_obo_list(cache, "bto.obo", "BTO", "BTO", px["lists"]["tissue"], facets.get("organismsPart", {}))
        t.insert(0, row("PRIDE", "PRIDE:0000442", "Tissue not applicable to dataset", "Not applicable",
                        ["not applicable", "no tissue", "cell culture only"], {"px_tool": True, "not_applicable": True}))
        write("tissue", t, {"source": SRC["bto.obo"], "version": v, **pxmeta})
        sources["tissue"] = {"bto": v, "url": SRC["bto.obo"], "downloaded": today, "count": len(t)}
    if "cell_type" in want:
        t, v = build_obo_list(cache, "cl-basic.obo", "CL", "CL", px["lists"]["celltype"], {})
        t.insert(0, row("", "", "not applicable", "Not applicable (no specific cell type)", ["none", "n/a"],
                        {"not_applicable": True, "px_omit": True,
                         "note": "cell_type is optional in submission.px; nothing is written for it. "
                                 "SDRF gets 'not applicable'."}))
        write("cell_type", t, {"source": SRC["cl-basic.obo"], "version": v, **pxmeta})
        sources["cell_type"] = {"cl": v, "url": SRC["cl-basic.obo"], "downloaded": today, "count": len(t)}
    if "disease" in want:
        t, v = build_obo_list(cache, "doid.obo", "DOID", "DOID", px["lists"]["disease"], facets.get("diseases", {}),
                              skip={"DOID:0000018"})
        t.insert(0, row("DOID", "DOID:0000018", "disease free", "Disease free",
                        ["healthy", "normal", "no disease", "Disease free"],
                        {"px_tool": True, "disease_free": True, "pride_term": "PRIDE:0000018",
                         "note": "Exactly what the PX Submission Tool writes (its disease list). DOID:0000018 is not "
                                 "a real DOID class; the PRIDE CV term is PRIDE:0000018 'Disease free', but the PX "
                                 "validator only accepts the DOID label for disease."}))
        t.insert(1, row("", "", "not applicable", "Not applicable (no disease studied)", ["none", "n/a"],
                        {"not_applicable": True, "px_omit": True,
                         "note": "disease is optional in submission.px; nothing is written. SDRF gets 'not applicable'."}))
        write("disease", t, {"source": SRC["doid.obo"], "version": v, **pxmeta})
        sources["disease"] = {"doid": v, "url": SRC["doid.obo"], "downloaded": today, "count": len(t)}
    if "species" in want:
        t, v = build_species(cache, px, facets)
        write("species", t, {"source": ["UniProt taxonomy (NEWT)", "NCBI taxonomy", "Swiss-Prot organism counts",
                                        "PRIDE Archive organism facet"], "version": v, **pxmeta})
        sources["species"] = {"uniprot_release": v["uniprot_release"], "url": [UNIPROT_TAX, NCBI_SUMMARY,
                              SWISSPROT_ORGS, PRIDE_FACETS], "downloaded": today, "count": len(t)}
    sources["px_tool"] = {"version": px["tool_version"], "url": px["source"], "extracted": px["extracted"]}
    (OUT / "sources.json").write_text(json.dumps(sources, indent=1))


if __name__ == "__main__":
    main()
