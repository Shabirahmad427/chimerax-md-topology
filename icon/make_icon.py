#!/usr/bin/env python3
"""Generate the MDTopology Toolshed icon.

Toolshed icons render at 64x64 (PNG/JPEG/GIF, under 2 MB) and the site
mishandles non-square images, so the icon is square and exported at 64.
Artwork is drawn at 8x and downsampled with LANCZOS for clean antialiasing.

The design says what this bundle uniquely does. A topology file carries
connectivity but no coordinates, a trajectory carries coordinates but no
connectivity, and the bundle fuses them. So the amber atoms are bare
coordinates, the blue atoms are bonded structure, and between them one bond
is mid-formation, fading from faint to solid.

The chain runs on a diagonal. Laid out horizontally it filled only about half
the canvas vertically and looked small on the Toolshed browse grid beside
icons that fill their square; the diagonal uses the square's longer axis
instead, so the artwork gains weight without steepening the bond angles into
something unmolecular.
"""
import math

import numpy as np
from PIL import Image, ImageChops, ImageDraw

S, N = 8, 64
C = N * S

BLUE  = (31, 111, 178)
DARK  = (38, 50, 56)
AMBER = (242, 165, 65)

N_ATOMS   = 5
N_LOOSE   = 2      # leading atoms drawn as bare coordinates
AMPLITUDE = 0.56   # zig-zag height, in units of the atom spacing
RADIUS    = 0.32   # atom radius, same units
BOND_W    = 0.22   # bond width, same units
TILT_DEG  = -45.0  # chain ascends to the right; 45 deg makes its
                   # bounding box near-square, so it fills the canvas
FILL      = 0.90   # fraction of the canvas the artwork spans


def layout():
    """Zig-zag in local units, rotated and scaled to fill the canvas."""
    pts = [(float(i), AMPLITUDE if i % 2 else 0.0) for i in range(N_ATOMS)]
    th = math.radians(TILT_DEG)
    cos, sin = math.cos(th), math.sin(th)
    pts = [(x * cos - y * sin, x * sin + y * cos) for x, y in pts]

    xs = [x for x, _ in pts]
    ys = [y for _, y in pts]
    span = max(max(xs) - min(xs), max(ys) - min(ys)) + 2 * RADIUS
    k = FILL * C / span
    cx = (max(xs) + min(xs)) / 2
    cy = (max(ys) + min(ys)) / 2
    return ([(C / 2 + (x - cx) * k, C / 2 + (y - cy) * k) for x, y in pts],
            RADIUS * k, BOND_W * k)



def alpha_ramp(a, b, lo=35, hi=255):
    """Linear ramp from lo at point a to hi at point b, across the canvas."""
    ax, ay = a
    bx, by = b
    dx, dy = bx - ax, by - ay
    denom = dx * dx + dy * dy
    ys, xs = np.mgrid[0:C, 0:C]
    t = ((xs - ax) * dx + (ys - ay) * dy) / denom
    return (lo + (hi - lo) * np.clip(t, 0.0, 1.0)).astype(np.uint8)


def build():
    """Atom radii are equal; only colour and connectivity carry meaning,
    because a size difference reads as sloppiness rather than intent at 64 px."""
    img = Image.new("RGBA", (C, C), (0, 0, 0, 0))
    d = ImageDraw.Draw(img)
    pts, r, w = layout()
    w = int(round(w))

    # bonds among the atoms that already have connectivity
    for a, b in list(zip(pts, pts[1:]))[N_LOOSE:]:
        d.line([a, b], fill=DARK + (255,), width=w)

    # the bond being made: solid toward the structure, fading toward the loose
    # coordinate, so the eye travels along the chain. Drawn as a solid line
    # masked by a linear alpha ramp -- stepping along it in short segments
    # banded visibly once the chain was put on a diagonal.
    a, b = pts[N_LOOSE - 1], pts[N_LOOSE]
    layer = Image.new("RGBA", (C, C), DARK + (0,))
    ImageDraw.Draw(layer).line([a, b], fill=DARK + (255,), width=w)
    ramp = Image.fromarray(alpha_ramp(a, b))
    layer.putalpha(ImageChops.multiply(layer.split()[3], ramp))
    img.alpha_composite(layer)

    for i, (x, y) in enumerate(pts):
        d.ellipse([x - r, y - r, x + r, y + r],
                  fill=(AMBER if i < N_LOOSE else BLUE) + (255,))
    return img


if __name__ == "__main__":
    import os
    os.chdir(os.path.dirname(os.path.abspath(__file__)))
    img = build()
    img.resize((N, N), Image.LANCZOS).save("icon-64.png")
    img.resize((256, 256), Image.LANCZOS).save("icon-256.png")
    print("wrote icon-64.png and icon-256.png")
