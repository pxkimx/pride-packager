# Changelog

## 0.1.3 — Start command fix (2026-12-01)
- **The Start command no longer restarts the app after you quit.** With `Start PRIDE Packager.command` (Terminal mode) the server
  ran inside `exec … | tee`; `exec` in a pipeline does not replace the script, so when the server stopped the launcher
  fell through into the double-click branch and started a second server. It now stops with the server. The
  double-clicked app was not affected. (Same fix as Paper Reader 1.6.2 and BioCanvas 1.2.3.)

## 0.1.2 — COMPLETE needs every raw file covered (2026-11-22)
- Fixed: a dataset was called COMPLETE when any mzTab was present, even if raw files added later were not in it.
  The app now reads which runs each mzTab (`ms_run[n]-location`) and mzIdentML (`SpectraData`) refers to and blocks
  Build, naming the uncovered raw files and how to fix it. Results that name runs missing from the raw files get a
  warning. In `submission.px` each result file now maps only to the raw/peak files it actually covers.
- Other web sites can no longer quit the app or change a project (same-origin check on every request that changes
  something).
- Toolbox Launcher's Light | Dark switch now reaches PRIDE Packager (`?appearance=` and the `toolbox-appearance`
  message).
- No more ResourceWarnings from psims' bundled vocabulary files; new tests for the quit-when-closed lifecycle
  (`tests/test_lifecycle.py`) and the same-origin check.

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
