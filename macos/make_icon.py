#!/usr/bin/env python3
"""Draw the app icon from the same geometry as the logo in web/index.html and build AppIcon.icns.

    python macos/make_icon.py

The SVG's 32-unit viewBox (a blue tile, five spectrum peaks and a gold baseline — a spectrum ready to deposit)
is scaled onto Apple's 1024 canvas, so the icon and the in-app mark cannot drift apart.
"""
from __future__ import annotations

import shutil
import subprocess
import tempfile
from pathlib import Path

from PIL import Image, ImageDraw

HERE = Path(__file__).resolve().parent
RES = HERE / "PRIDE Packager.app" / "Contents" / "Resources"
SS, CANVAS, INSET, BOX = 4, 1024, 100, 824
TILE, PEAK, BASE = "#0b5cad", "#ffffff", "#ffd479"
PEAKS = [(8, 12), (12, 7), (16, 15), (20, 10), (24, 17)]      # (x, top); every peak stands on y = 23


def main():
    N = CANVAS * SS
    im = Image.new("RGBA", (N, N), (0, 0, 0, 0))
    d = ImageDraw.Draw(im)
    u = BOX * SS / 32.0
    o = INSET * SS
    P = lambda x, y: (o + x * u, o + y * u)  # noqa: E731
    d.rounded_rectangle([P(0, 0), P(32, 32)], radius=8 * u, fill=TILE)
    w = int(2.2 * u)
    for x, top in PEAKS:
        d.line([P(x, 23), P(x, top)], fill=PEAK, width=w)
        for y in (top, 23):
            d.ellipse([P(x - 1.1, y - 1.1), P(x + 1.1, y + 1.1)], fill=PEAK)
    d.line([P(6, 25.5), P(26, 25.5)], fill=BASE, width=int(1.6 * u))
    for x in (6, 26):
        d.ellipse([P(x - .8, 25.5 - .8), P(x + .8, 25.5 + .8)], fill=BASE)
    im = im.resize((CANVAS, CANVAS), Image.LANCZOS)
    RES.mkdir(parents=True, exist_ok=True)
    im.save(RES / "AppIcon.png")
    if shutil.which("iconutil"):
        with tempfile.TemporaryDirectory() as td:
            iset = Path(td) / "AppIcon.iconset"
            iset.mkdir()
            for s in (16, 32, 128, 256, 512):
                im.resize((s, s), Image.LANCZOS).save(iset / f"icon_{s}x{s}.png")
                im.resize((2 * s, 2 * s), Image.LANCZOS).save(iset / f"icon_{s}x{s}@2x.png")
            subprocess.run(["iconutil", "-c", "icns", str(iset), "-o", str(RES / "AppIcon.icns")], check=True)
    print("wrote", RES / "AppIcon.png")


if __name__ == "__main__":
    main()
