# PRIDE Packager

A guided Mac app that prepares a proteomics dataset for deposition in **PRIDE / ProteomeXchange**. Give it your raw
files and search results; it works out what PRIDE needs, creates whatever is missing, checks everything the way
PRIDE's validator will, and builds one folder ready to upload with PRIDE's own Submission Tool.

## The steps

1. **Data** — choose raw files and the search-output folder(s) on your Mac (they are read in place, never copied
   until you build). Each file is recognised and given its PRIDE type: RAW, PEAK, RESULT, SEARCH, QUANT, FASTA,
   SPECTRUM_LIBRARY, EXPERIMENTAL_DESIGN or OTHER. Instrument model, acquisition date, scan counts and DDA/DIA are
   read from the raw files straight away.
2. **Results** — says whether the dataset can be a **COMPLETE** submission (identifications in a standard format, so
   PRIDE links each one to its spectrum) or a **PARTIAL** one, and creates the missing pieces: mzTab and/or
   mzIdentML from a DIA-NN report, mzML peak lists from Thermo raw files.
3. **Describe** — title, description, protocols, species, tissue, instrument, modifications, contacts. Controlled
   vocabulary pickers (NEWT, BTO, CL, DOID, PSI-MS, UNIMOD/PSI-MOD, PRIDE) work offline; terms the app read from your
   files are offered with one click. "Draft data processing from my files" writes a first draft from the search
   software's own log (only facts found in the files). Your contact details are remembered.
4. **Samples** — an SDRF-Proteomics sample sheet, one row per raw file (optional but recommended).
5. **Check & Build** — the full checklist, validation of result files, peak lists and FASTA, then the package:
   type folders, PRIDE-safe unique names, hard links (no extra space on the same disk), `submission.px`,
   `checksum.txt` (SHA-1, PRIDE's format), SDRF and a README.
6. **Submit** — how to upload with the PX Submission Tool (load `submission.px`) or Globus, and what happens next.

PRIDE Packager never logs in to PRIDE and never uploads anything.

## Run
- The app: double-click `PRIDE Packager.app` (or the copy in `~/Desktop/Toolbox`). Port 8782.
- From source: `./dev.sh` (auto-reload, does not quit when the tab closes). Tests: `pytest tests/`.

## Supported search output
DIA-NN (1.8 tsv, 1.9/2.x parquet; converted to mzTab/mzIdentML), MaxQuant, FragPipe, Sage, Spectronaut,
Proteome Discoverer, Mascot, OpenMS, pepXML/protXML — the last ones as SEARCH files for a PARTIAL submission,
or COMPLETE if you also have mzIdentML/mzTab.

## Vocabulary data
`server/data/vocab/` holds offline subsets of public ontologies: NCBI Taxonomy (via UniProt), BTO, Cell Ontology,
Disease Ontology, PSI-MS, UNIMOD, PSI-MOD and the PRIDE CV. Versions and source URLs are in `sources.json`;
each ontology keeps its own licence. `tests/build_vocab.py` rebuilds them.

## Download and licence
The ready-to-run Mac app and a short guide: https://paul-h-kim.com/software/pride-packager
Source: https://github.com/pxkimx/pride-packager · MIT licence (see `LICENSE`), © 2026 Paul H. Kim.
