# Changelog

## 0.1.1 — public source (2026-10-29)
- Source published at https://github.com/pxkimx/pride-packager (MIT licence).
- The example submission name on the start screen is now a generic one.

## 0.1.0 — first version (2026-10-29)
- Guided steps: Data → Results → Describe → Samples → Check & Build → Submit.
- Recognises raw files of every vendor, peak lists, mzIdentML/mzTab, and the output of DIA-NN, MaxQuant, FragPipe,
  Sage, Spectronaut and Proteome Discoverer; assigns PRIDE file types and PRIDE-safe unique names.
- Creates what is missing: instrument details from raw files, mzTab / mzIdentML from a DIA-NN report, mzML peak lists
  from Thermo raw files, SHA-1 checksum.txt, submission.px, an SDRF sample sheet and a README; a data-processing draft
  from the search software's own log.
- Checks what PRIDE's validator checks; builds one folder with hard links (no extra space on the same disk).
- Light | Dark theme, quits when its window is closed, Mac app with its own icon.
