"""
Compares rendered PNGs with the baselines.

    python devtools/plotting/compare.py BASELINE_DIR NEW_DIR OUT_DIR

For each PNG in BASELINE_DIR that also exists in NEW_DIR it prints the
fraction of differing pixels (when the sizes match) and writes a
side-by-side image (baseline left, new right) to OUT_DIR for inspection.
"""

import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg


def load(path):
    img = mpimg.imread(path)
    if img.dtype != np.float32 and img.dtype != np.float64:
        img = img / 255.0
    if img.ndim == 2:
        img = np.dstack([img] * 3)
    return img[:, :, :3]


def diff_fraction(a, b, tol=0.1):
    if a.shape != b.shape:
        return None
    return float(np.mean(np.abs(a - b).max(axis=2) > tol))


def side_by_side(a, b):
    h = max(a.shape[0], b.shape[0])
    pad = lambda im: np.vstack([im, np.ones((h - im.shape[0], im.shape[1], 3))])
    gap = np.full((h, 10, 3), 0.5)
    return np.hstack([pad(a), gap, pad(b)])


def main(base, new, out):
    os.makedirs(out, exist_ok=True)
    results = {}
    for name in sorted(os.listdir(base)):
        if not name.endswith(".png") or not os.path.exists(os.path.join(new, name)):
            continue
        a, b = load(os.path.join(base, name)), load(os.path.join(new, name))
        frac = diff_fraction(a, b)
        results[name] = frac
        mpimg.imsave(os.path.join(out, name), np.clip(side_by_side(a, b), 0, 1))
        size = f"{a.shape[1]}x{a.shape[0]} vs {b.shape[1]}x{b.shape[0]}"
        print(f"{name:25s} {size:22s} differing pixels: "
              f"{'n/a (sizes differ)' if frac is None else f'{100 * frac:.2f}%'}")
    return results


if __name__ == "__main__":
    main(*sys.argv[1:4])
