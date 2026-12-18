#!/usr/bin/env python3
"""Generate the MDTopology Toolshed icon.

Toolshed icons render at 64x64 (PNG/JPEG/GIF, under 2 MB) and the site
mishandles non-square images, so the icon is square and exported at 64.
Artwork is drawn at 8x and downsampled with LANCZOS for clean antialiasing.

The design says what this bundle uniquely does. A topology file carries
connectivity but no coordinates; a trajectory carries coordinates but no
connectivity; the bundle fuses them. So the amber atoms on the left are bare
coordinates, the blue atoms on the right are bonded structure, and between
them one bond is mid-formation, fading from faint to solid left to right.
"""
from PIL import Image, ImageDraw

S, N = 8, 64
C = N * S

BLUE  = (31, 111, 178)
DARK  = (38, 50, 56)
AMBER = (242, 165, 65)


def canvas():
    img = Image.new("RGBA", (C, C), (0, 0, 0, 0))
    return img, ImageDraw.Draw(img)


def disc(d, cx, cy, r, fill):
    d.ellipse([cx - r, cy - r, cx + r, cy + r], fill=fill)


def zigzag(n, x0, x1, hi, lo, phase=0):
    return [(int(x0 + (x1 - x0) * i / (n - 1)), hi if (i + phase) % 2 else lo)
            for i in range(n)]


def build():
    """Atom radii are equal; only colour and connectivity carry meaning,
    because a size difference reads as sloppiness rather than intent at 64 px."""
    img, d = canvas()
    r, w = int(C * 0.102), int(C * 0.072)
    pts = zigzag(5, C * 0.135, C * 0.865, int(C * 0.355), int(C * 0.645))

    # fully formed bonds on the right
    for a, b in list(zip(pts, pts[1:]))[2:]:
        d.line([a, b], fill=DARK + (255,), width=w)

    # the bond being made: solid toward the structure, fading toward the loose
    # coordinate, so the eye travels left to right. A gradient rather than a
    # dashed line, because dashes vanish at 64 px.
    a, b = pts[1], pts[2]
    steps = 14
    for i in range(steps):
        t0, t1 = i / steps, (i + 1) / steps
        seg = [(int(a[0] + (b[0] - a[0]) * t0), int(a[1] + (b[1] - a[1]) * t0)),
               (int(a[0] + (b[0] - a[0]) * t1), int(a[1] + (b[1] - a[1]) * t1))]
        d.line(seg, fill=DARK + (int(35 + 220 * t0),), width=w)

    for i, p in enumerate(pts):
        disc(d, *p, r, (AMBER if i <= 1 else BLUE) + (255,))
    return img


if __name__ == "__main__":
    import os
    os.chdir(os.path.dirname(os.path.abspath(__file__)))
    img = build()
    img.resize((N, N), Image.LANCZOS).save("icon-64.png")
    img.resize((256, 256), Image.LANCZOS).save("icon-256.png")
    print("wrote icon-64.png and icon-256.png")
