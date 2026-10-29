"""Write a small, SIMULATED DIA dataset for tests, the self-test and website screenshots.

    python tests/make_demo.py <out_dir>

Real human protein sequences (UniProt, reviewed; downloaded once, cached next to this file) are digested with
trypsin; four runs (2 control, 2 treated) are written as indexed mzML with one MS1 + 20 DIA MS2 windows per cycle,
and every identified precursor gets b/y fragment peaks in the MS2 scan nearest its elution apex. A DIA-NN 1.8-style
main report (with MS2.Scan) plus precursor and protein-group matrices describe exactly those identifications.
Nothing here is real measurement data; the README written alongside says so.
"""
from __future__ import annotations

import csv
import math
import random
import sys
import urllib.request
from pathlib import Path

PROTON, WATER = 1.007276467, 18.0105646863
MONO = {"G": 57.021463735, "A": 71.037113805, "S": 87.032028435, "P": 97.052763875, "V": 99.068413945,
        "T": 101.047678505, "C": 103.009184505 + 57.021464, "L": 113.084064015, "I": 113.084064015,
        "N": 114.042927470, "D": 115.026943065, "Q": 128.058577540, "K": 128.094963050, "E": 129.042593135,
        "M": 131.040484645, "H": 137.058911875, "F": 147.068413945, "R": 156.101111050, "Y": 163.063328575,
        "W": 186.079312980}
ACCESSIONS = ["P04406", "P60709", "P68371", "P07900", "P06733", "P14618", "P04075", "P00338", "P08670", "P68104",
              "P11021", "P10809", "P07437", "P62258", "P63104", "P31946", "P23528", "P62937", "P06748", "P07737",
              "P13639", "P26641", "P29401", "P30101", "P38646", "P40926", "P52272", "P61978", "P62805", "P0DMV9",
              "Q06830", "P32119", "P00558", "P18669", "P09211", "P63244", "P61981", "P27348", "P37802", "P02768"]
HERE = Path(__file__).resolve().parent
CACHE = HERE / "data" / "demo_human_40.fasta"
RUNS = ["Demo_HeLa_DIA_Ctrl_1", "Demo_HeLa_DIA_Ctrl_2", "Demo_HeLa_DIA_Treat_1", "Demo_HeLa_DIA_Treat_2"]
WINDOWS = [(400 + 25 * i, 425 + 25 * i) for i in range(20)]
CYCLE_S = 2.4


def fasta() -> str:
    if not CACHE.exists():
        CACHE.parent.mkdir(parents=True, exist_ok=True)
        q = "+OR+".join(f"accession:{a}" for a in ACCESSIONS)
        with urllib.request.urlopen(f"https://rest.uniprot.org/uniprotkb/stream?format=fasta&query={q}", timeout=60) as r:
            CACHE.write_bytes(r.read())
    return CACHE.read_text()


def proteins(txt: str):
    out, acc, desc, seq = [], None, "", []
    for line in txt.splitlines():
        if line.startswith(">"):
            if acc:
                out.append((acc, desc, "".join(seq)))
            head = line[1:]
            acc, desc, seq = head.split(" ")[0], head, []
        else:
            seq.append(line.strip())
    if acc:
        out.append((acc, desc, "".join(seq)))
    return out


def digest(seq: str):
    peps, start = [], 0
    for i, a in enumerate(seq):
        if a in "KR" and (i + 1 >= len(seq) or seq[i + 1] != "P"):
            peps.append(seq[start:i + 1])
            start = i + 1
    peps.append(seq[start:])
    return [p for p in peps if 7 <= len(p) <= 25 and all(c in MONO for c in p)]


def mass(p):
    return sum(MONO[a] for a in p) + WATER


def fragments(p, z=1):
    out = []
    for i in range(1, len(p)):
        b = sum(MONO[a] for a in p[:i]) + PROTON
        y = sum(MONO[a] for a in p[i:]) + WATER + PROTON
        out += [b, y]
    return out


def main(out: Path, seed: int = 3):
    from psims.mzml.writer import MzMLWriter
    rng = random.Random(seed)
    out.mkdir(parents=True, exist_ok=True)
    prots = proteins(fasta())
    (out / "human_demo_40proteins.fasta").write_text(fasta())
    # precursors: tryptic peptides seen in this demo, with RT and charge
    pre = []
    for acc, desc, seq in prots:
        gene = next((t[3:] for t in desc.split() if t.startswith("GN=")), acc.split("|")[1])
        uid = acc.split("|")[1]
        for pep in rng.sample(digest(seq), min(9, len(digest(seq)))):
            z = 2 if len(pep) < 14 else rng.choice([2, 3])
            mz = (mass(pep) + z * PROTON) / z
            if not 400 <= mz < 900:
                continue
            hyd = sum(pep.count(a) for a in "LIVFWMY") / len(pep)
            pre.append({"pep": pep, "z": z, "mz": mz, "prot": uid, "gene": gene, "rt": 6 + 46 * min(1, hyd * 1.4 + rng.random() * 0.35),
                        "lfc": rng.choice([0] * 7 + [1.2, -1.1, 1.6])})
    by_run = {}
    for r_i, run in enumerate(RUNS):
        treat = "Treat" in run
        n_cycles = int(60 * 60 / CYCLE_S)                     # a 60-min gradient
        apex_scan, spectra = {}, []
        scan = 0
        # which cycle each precursor peaks in
        peak_cycle = {i: int(p["rt"] * 60 / CYCLE_S + rng.gauss(0, 3)) for i, p in enumerate(pre)}
        by_cycle = {}
        for i, c in peak_cycle.items():
            by_cycle.setdefault(c, []).append(i)
        with MzMLWriter(open(out / f"{run}.mzML", "wb"), close=True) as w:
            w.controlled_vocabularies()
            w.file_description(["MS1 spectrum", "MSn spectrum"])
            w.software_list([{"id": "pride_packager_demo", "version": "0.1.0", "params": ["custom unreleased software tool"]}])
            w.instrument_configuration_list([w.InstrumentConfiguration(id="IC1", component_list=[], params=["Orbitrap Exploris 480"])])
            w.data_processing_list([{"id": "dp", "processing_methods": [{"order": 0, "software_reference": "pride_packager_demo",
                                                                         "params": ["Conversion to mzML"]}]}])
            with w.run(id=run, instrument_configuration="IC1"):
                with w.spectrum_list(count=n_cycles * (1 + len(WINDOWS))):
                    for c in range(n_cycles):
                        rt = c * CYCLE_S
                        scan += 1
                        mz1 = sorted(rng.uniform(380, 920) for _ in range(40))
                        w.write_spectrum(mz1, [rng.uniform(1e3, 3e4) for _ in mz1], id=f"controllerType=0 controllerNumber=1 scan={scan}",
                                         params=["MS1 spectrum", {"ms level": 1}, "centroid spectrum"],
                                         scan_start_time=rt / 60)
                        here = by_cycle.get(c, [])
                        for lo, hi in WINDOWS:
                            scan += 1
                            frag_mz, frag_i = [rng.uniform(150, 1500) for _ in range(15)], [rng.uniform(200, 3000) for _ in range(15)]
                            for i in here:
                                p = pre[i]
                                if lo <= p["mz"] < hi:
                                    apex_scan[i] = scan
                                    for f in fragments(p["pep"]):
                                        if 150 < f < 1800:
                                            frag_mz.append(f)
                                            frag_i.append(rng.uniform(5e3, 8e4))
                            o = sorted(range(len(frag_mz)), key=frag_mz.__getitem__)
                            w.write_spectrum([frag_mz[k] for k in o], [frag_i[k] for k in o],
                                             id=f"controllerType=0 controllerNumber=1 scan={scan}",
                                             params=["MSn spectrum", {"ms level": 2}, "centroid spectrum"], scan_start_time=rt / 60,
                                             precursor_information={"mz": (lo + hi) / 2, "charge": 2, "isolation_window": [12.5, (lo + hi) / 2, 12.5],
                                                                    "activation": ["beam-type collision-induced dissociation", {"collision energy": 28}]})
            w.format()
        rows = []
        for i, p in enumerate(pre):
            if i not in apex_scan or rng.random() < 0.06:          # a few precursors not found in every run
                continue
            q = 10 ** rng.uniform(-5, -2.05)
            inten = 10 ** rng.uniform(4.5, 7) * (2 ** p["lfc"] if treat else 1) * rng.lognormvariate(0, 0.12)
            ms = p["pep"].replace("C", "C(UniMod:4)")
            rows.append({"File.Name": f"{run}.mzML", "Run": run, "Protein.Group": p["prot"], "Protein.Ids": p["prot"],
                         "Protein.Names": "", "Genes": p["gene"], "Modified.Sequence": ms, "Stripped.Sequence": p["pep"],
                         "Precursor.Id": f"{ms}{p['z']}", "Precursor.Charge": p["z"], "Q.Value": f"{q:.6g}",
                         "PEP": f"{q * 3:.6g}", "Global.Q.Value": f"{q:.6g}", "PG.Q.Value": f"{q / 2:.6g}",
                         "RT": f"{peak_cycle[i] * CYCLE_S / 60:.4f}", "MS2.Scan": apex_scan[i], "CScore": f"{0.9 + rng.random() / 10:.4f}",
                         "Precursor.Quantity": f"{inten:.1f}", "Precursor.Normalised": f"{inten:.1f}", "Proteotypic": 1,
                         "Precursor.Mz": f"{p['mz']:.5f}"})
        by_run[run] = rows
    cols = list(next(iter(by_run.values()))[0].keys())
    with open(out / "report.tsv", "w", newline="") as f:
        wr = csv.DictWriter(f, cols, delimiter="\t")
        wr.writeheader()
        for rows in by_run.values():
            wr.writerows(rows)
    # matrices
    pids = sorted({r["Precursor.Id"] for rows in by_run.values() for r in rows})
    look = {(r["Run"], r["Precursor.Id"]): r for rows in by_run.values() for r in rows}
    with open(out / "report.pr_matrix.tsv", "w") as f:
        f.write("\t".join(["Protein.Group", "Genes", "Precursor.Id"] + [f"{r}.mzML" for r in RUNS]) + "\n")
        for pid in pids:
            any_r = next(look[(r, pid)] for r in RUNS if (r, pid) in look)
            f.write("\t".join([any_r["Protein.Group"], any_r["Genes"], pid] + [look[(r, pid)]["Precursor.Quantity"] if (r, pid) in look else "" for r in RUNS]) + "\n")
    with open(out / "report.pg_matrix.tsv", "w") as f:
        f.write("\t".join(["Protein.Group", "Genes"] + [f"{r}.mzML" for r in RUNS]) + "\n")
        for acc in sorted({r["Protein.Group"] for rows in by_run.values() for r in rows}):
            gene = next(r["Genes"] for rows in by_run.values() for r in rows if r["Protein.Group"] == acc)
            vals = []
            for run in RUNS:
                s = sum(float(r["Precursor.Quantity"]) for r in by_run[run] if r["Protein.Group"] == acc)
                vals.append(f"{s:.1f}" if s else "")
            f.write("\t".join([acc, gene] + vals) + "\n")
    (out / "README_DEMO.txt").write_text(
        "SIMULATED demo dataset made by PRIDE Packager's tests/make_demo.py. Not measured data: the spectra are "
        "synthetic, the protein sequences are real human UniProt entries, and the 'DIA-NN' report describes the "
        "simulated identifications. Use it to try the app, never as real data.\n")
    print(f"wrote {len(RUNS)} runs, {sum(len(r) for r in by_run.values())} identifications, {len(pre)} precursors -> {out}")


if __name__ == "__main__":
    main(Path(sys.argv[1] if len(sys.argv) > 1 else "demo_data"))
