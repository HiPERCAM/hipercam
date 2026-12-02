"""
Times light-curve drawing in-process (like bench_draw.py for images): the
reduce layout of 5 panels, 5 series (2 with error bars), one point added
to each per update; median flush and paint times at several sizes.

    PYTHONPATH=. python devtools/plotting/bench_draw_lc.py [GL]
"""

import json
import os
import sys
import time

import numpy as np


def main(gl="0", sizes=(1000, 10000, 50000)):
    os.environ["HIPERCAM_PLOT_OPENGL"] = gl
    from hipercam.plotting.qt.app import get_app
    from hipercam.plotting.qt.dispatch import Dispatcher

    app = get_app()
    d = Dispatcher()
    noreply = lambda r: None
    d.handle(("open", "tok", "lc", "bench", 0, 0, False, None), noreply)
    d.windows["lc"].resize(1000, 750)
    specs = [dict(ylabel=l, x1=0, x2=1, y1=-2, y2=2, height=h)
             for l, h in (("Mags", 1), ("X", 0.25), ("Y", 0.25), ("% trans", 0.5), ("FWHM", 0.5))]
    d.handle(("xy_panels", "tok", specs, "Time"), noreply)
    series = [(0, 0, 2, 11), (0, 1, 3, None), (1, 2, 4, None), (3, 3, 6, None), (4, 4, 8, 14)]
    for pid, sid, dcol, ecol in series:
        d.handle(("series", "tok", pid, sid, dcol, ecol, None), noreply)
    rng = np.random.default_rng(1)
    total = max(sizes)

    def add(n0, n):
        t = np.arange(n0, n0 + n, dtype=float)
        for pid, sid, dcol, ecol in series:
            f = np.sin(t / 500) + rng.normal(0, 0.1, n)
            symb = np.where(rng.random(n) < 0.01, 5, 17).astype(np.int16)
            d.handle(("append", "tok", sid, t, f, np.full(n, 0.1), symb), noreply)

    n = 0
    for size in sizes:
        add(n, size - n)
        n = size
        for pid in range(len(specs)):
            d.handle(("limits", "tok", pid, 0, 1.1 * total, None, None), noreply)
        d.flush()
        app.processEvents()
        fl, pt = [], []
        for k in range(40):
            add(n, 1)
            n += 1
            t0 = time.perf_counter()
            d.flush()
            t1 = time.perf_counter()
            app.processEvents()
            t2 = time.perf_counter()
            fl.append(t1 - t0)
            pt.append(t2 - t1)
        print(json.dumps(dict(opengl=gl, points=size, flush_ms=1e3 * float(np.median(fl)),
                              paint_ms=1e3 * float(np.median(pt)))), flush=True)


if __name__ == "__main__":
    main(*(sys.argv[1:2] or ["0"]))
