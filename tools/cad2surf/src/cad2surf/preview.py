"""Preview images with Pillow: the 2-D polyline coloured by patch, or the 3-D mesh in an oblique parallel projection
(flat shading, painter's algorithm), with a legend of the patch names."""

from __future__ import annotations

import numpy as np

PALETTE = [(31, 119, 180), (255, 127, 14), (44, 160, 44), (214, 39, 40), (148, 103, 189), (140, 86, 75),
           (227, 119, 194), (127, 127, 127), (188, 189, 34), (23, 190, 207)]


def _canvas(size):
    from PIL import Image, ImageDraw

    img = Image.new("RGB", size, "white")
    return img, ImageDraw.Draw(img)


def _legend(draw, names, colours, x0=10, y0=10):
    for i, (t, n) in enumerate(sorted(names.items())):
        c = colours[t]
        draw.rectangle([x0, y0 + 16 * i, x0 + 10, y0 + 16 * i + 10], fill=c)
        draw.text((x0 + 16, y0 + 16 * i - 1), f"{t}: {n}", fill="black")


def _fit(P, size, margin=40, legend=170):
    lo, hi = P.min(0), P.max(0)
    span = np.maximum(hi - lo, 1e-300)
    s = min((size[0] - 2 * margin - legend) / span[0], (size[1] - 2 * margin) / span[1])
    Q = (P - lo) * s
    Q[:, 0] += margin + legend
    Q[:, 1] = size[1] - margin - Q[:, 1]
    return Q


def preview_2d(path, X, segs, tags, names, size=(1000, 500)):
    img, d = _canvas(size)
    colours = {t: PALETTE[i % len(PALETTE)] for i, t in enumerate(sorted(names))}
    Q = _fit(X[:, :2], size)
    for (a, b), t in zip(segs, tags):
        d.line([tuple(Q[a]), tuple(Q[b])], fill=colours[t], width=3)
        m = (Q[a] + Q[b]) / 2
        v = Q[b] - Q[a]
        nrm = np.array([-v[1], v[0]])                  # (y axis flipped: the outward normal of the region)
        L = np.linalg.norm(nrm)
        if L > 0 and np.linalg.norm(v) > 12:
            e = m + 6 * nrm / L
            d.line([tuple(m), tuple(e)], fill=(160, 160, 160), width=1)
    _legend(d, names, colours)
    img.save(path)


def preview_3d(path, X, tris, tags, names, size=(1000, 700)):
    img, d = _canvas(size)
    colours = {t: PALETTE[i % len(PALETTE)] for i, t in enumerate(sorted(names))}
    az, el = np.radians(-35), np.radians(25)
    R1 = np.array([[np.cos(az), -np.sin(az), 0], [np.sin(az), np.cos(az), 0], [0, 0, 1]])
    R2 = np.array([[1, 0, 0], [0, np.cos(el), -np.sin(el)], [0, np.sin(el), np.cos(el)]])
    R = R2 @ np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0]]) @ R1        # view along -y' after the turns
    Y = X @ R.T
    Q = _fit(Y[:, :2], size)
    a, b, c = Y[tris[:, 0]], Y[tris[:, 1]], Y[tris[:, 2]]
    n = np.cross(b - a, c - a)
    n /= np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
    depth = (a[:, 2] + b[:, 2] + c[:, 2]) / 3
    light = np.array([0.3, 0.5, 0.8])
    light /= np.linalg.norm(light)
    for i in np.argsort(depth):
        if n[i, 2] <= 0:                               # back face (facing away from the viewer at +z)
            continue
        shade = 0.35 + 0.65 * max(0.0, float(n[i] @ light))
        col = tuple(int(ch * shade + 64 * (1 - shade)) for ch in colours[tags[i]])
        d.polygon([tuple(Q[tris[i, 0]]), tuple(Q[tris[i, 1]]), tuple(Q[tris[i, 2]])], fill=col,
                  outline=(60, 60, 60))
    _legend(d, names, colours)
    img.save(path)
