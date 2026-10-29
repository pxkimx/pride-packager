"""Helper programs: ThermoRawFileParser (Thermo .raw -> mzML and instrument metadata).

MassSpec Bench (same user, same Mac) already downloads ThermoRawFileParser; its copy is reused when it runs.
Otherwise the same self-contained macOS release is downloaded once into common.TOOLS. Nothing needs .NET or Mono.
Anything that needs the internet degrades to a UserFacingError with a plain-language message.
"""
from __future__ import annotations

import os
import platform
import shutil
import stat
import subprocess
import urllib.request
import zipfile
from pathlib import Path

from .common import TOOLS, UserFacingError

ARM = platform.machine() == "arm64"
TRFP_VERSION = "2.0.0-dev"
TRFP_URL = ("https://github.com/CompOmics/ThermoRawFileParser/releases/download/v.2.0.0-dev/"
            + ("ThermoRawFileParser-v.2.0.0-dev-osx-arm64.zip" if ARM else "ThermoRawFileParser-v.2.0.0-dev-osx.zip"))
TRFP_EXE = "ThermoRawFileParser"
MASSSPEC_BENCH_TRFP = (Path.home() / "Library" / "Application Support" / "MassSpecBench" / "tools"
                       / "ThermoRawFileParser" / TRFP_EXE)

_cache: dict[str, Path] = {}


def _report(progress, fraction: float, message: str) -> None:
    """progress may be a Job (has .progress), a callable(fraction, message) or a callable(message)."""
    if progress is None:
        return
    if hasattr(progress, "progress"):
        progress.progress(fraction, message)
        return
    try:
        progress(fraction, message)
    except TypeError:
        progress(message)


def _adhoc_sign(exe: Path) -> None:
    """Apple Silicon kills an arm64 executable without any code signature (SIGKILL, exit 137, before it prints
    anything). Unsigned release binaries get an ad-hoc signature, as Homebrew does; no identity, no system change."""
    if platform.system() != "Darwin":
        return
    try:
        if subprocess.run(["codesign", "-v", str(exe)], capture_output=True, timeout=60).returncode != 0:
            subprocess.run(["codesign", "--force", "--sign", "-", str(exe)], capture_output=True, timeout=120)
    except Exception:  # noqa: BLE001 - _runs() below decides whether the program is usable
        pass


def _runs(exe: Path) -> bool:
    """True if the program starts and prints its version (catches unsigned/quarantined/wrong-architecture copies)."""
    try:
        r = subprocess.run([str(exe), "--version"], capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.TimeoutExpired):
        return False
    return r.returncode == 0 and any(ch.isdigit() for ch in (r.stdout + r.stderr))


def _usable(exe: Path) -> bool:
    if not (exe.is_file() and os.access(exe, os.X_OK)):
        return False
    if _runs(exe):
        return True
    _adhoc_sign(exe)          # an unsigned copy is killed with exit 137; sign and try once more
    return _runs(exe)


def _candidates():
    env = os.environ.get("PP_THERMORAWFILEPARSER")
    if env:
        yield Path(env)
    yield MASSSPEC_BENCH_TRFP
    d = TOOLS / "ThermoRawFileParser"
    if d.exists():
        yield from (p for p in d.rglob(TRFP_EXE) if p.is_file())
    found = shutil.which(TRFP_EXE)
    if found:
        yield Path(found)


def thermorawfileparser(progress=None) -> Path:
    """Path to a working ThermoRawFileParser executable, downloading it on first use.

    Order: env PP_THERMORAWFILEPARSER, MassSpec Bench's copy, PRIDE Packager's own copy, PATH, then download.
    """
    cached = _cache.get("trfp")
    if cached and cached.exists():
        return cached
    for p in _candidates():
        if _usable(p):
            _cache["trfp"] = p
            return p

    d = TOOLS / "ThermoRawFileParser"
    d.mkdir(parents=True, exist_ok=True)
    arc = d / TRFP_URL.rsplit("/", 1)[-1]
    _report(progress, 0.0, "Downloading ThermoRawFileParser (first use only, about 60 MB)")
    try:
        with urllib.request.urlopen(TRFP_URL, timeout=60) as r, open(arc, "wb") as f:
            total = int(r.headers.get("Content-Length") or 0)
            done = 0
            while True:
                b = r.read(1 << 20)
                if not b:
                    break
                f.write(b)
                done += len(b)
                if total:
                    _report(progress, 0.9 * done / total, f"Downloading ThermoRawFileParser: {done >> 20} of {total >> 20} MB")
    except Exception as e:  # noqa: BLE001
        arc.unlink(missing_ok=True)
        raise UserFacingError(
            "ThermoRawFileParser (needed to read Thermo .raw files) is downloaded on first use, and the download "
            f"did not work ({type(e).__name__}). Check the internet connection and try again, or convert the raw "
            "file to mzML elsewhere and add the mzML instead.") from e
    try:
        with zipfile.ZipFile(arc) as z:
            z.extractall(d)
    except zipfile.BadZipFile as e:
        raise UserFacingError("The ThermoRawFileParser download was incomplete. Please try again.") from e
    finally:
        arc.unlink(missing_ok=True)
    # a quarantine flag on a downloaded binary makes macOS refuse to run it
    subprocess.run(["xattr", "-dr", "com.apple.quarantine", str(d)], capture_output=True)
    for p in d.rglob(TRFP_EXE):
        if p.is_file():
            p.chmod(p.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
            if _usable(p):
                _cache["trfp"] = p
                _report(progress, 1.0, "ThermoRawFileParser ready")
                return p
    raise UserFacingError("ThermoRawFileParser was downloaded but does not start on this Mac. "
                          f"Delete the folder {d} and try again.")
