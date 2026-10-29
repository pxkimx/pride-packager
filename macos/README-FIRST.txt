PRIDE Packager — how to start
================================

1. Move "PRIDE Packager.app" anywhere (a copy is in ~/Desktop/Toolbox).

2. First open only — if macOS says the app is "damaged" or "cannot be verified" (it is not signed with a paid
   Apple certificate): open Terminal, type   xattr -cr   (with a space), drag the app into the window, press Return.

3. The first launch installs its Python packages into ~/Library/Application Support/PRIDEPackager (1–2 minutes,
   needs internet). Later launches take a few seconds. Your browser opens http://localhost:8782.
   The app quits by itself when you close its browser tab (a reload does not quit it).

4. Thermo .raw files are read with ThermoRawFileParser; if MassSpec Bench has already downloaded it, that copy is used,
   otherwise it is downloaded once (~35 MB).

PRIDE Packager prepares the package; you upload it with PRIDE's own PX Submission Tool and your PRIDE account.
Log: ~/Library/Application Support/PRIDEPackager/pride-packager.log
Needs Python 3.10–3.13 from python.org.
