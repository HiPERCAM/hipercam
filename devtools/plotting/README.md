# Plotting development tools

Scripts used while moving hipercam's PGPLOT plotting onto the pluggable
`hipercam.plotting` package. They are not installed with hipercam.

Run them from the repository root with `PYTHONPATH=.` so that the checkout
(rather than any installed copy of hipercam) is used.

* `pgplot_baselines.py` — renders reference PNGs with the *original*
  PGPLOT code. Only runs against the phase-0 commit (`f31ee1b`), as it uses
  the since-removed `hipercam.pgp`; its output is kept in `baselines/`.
* `bench_pgplot_original.py` — timings of the original PGPLOT code, kept in
  `baselines/bench_pgplot_original.jsonl`. Lines with `"device": "7/xs"` were
  measured on a real XQuartz window; the others on PGPLOT's in-memory PNG
  driver.

* `scenarios.py` — renders the same scenarios through `hipercam.plotting`
  with any backend; `compare.py` diffs/juxtaposes renders with the
  baselines. `pyqtgraph_renders/` holds the pyqtgraph renders.
* `mpl_render.py` — draws a CCD, apertures, defects and fringe pairs with
  `hipercam.mpl` to a PNG (Agg), to check the matplotlib look.
* `bench_draw.py`, `bench_draw_lc.py` — drawing costs alone (in-process,
  on screen) for image and light curve plots, comparing the image items
  (HIPERCAM_PLOT_IMAGE), dots vs lines (HIPERCAM_PLOT_LC) and OpenGL.
* `bench_plotting.py` — timings of the new backends (pgplot, pyqtgraph via
  the plot server, pyqtgraph in-process); `server_check.py` exercises the
  plot server. Results are summarised in `RESULTS.md`.

Synthetic data for all of these lives in `hipercam/tests/plotting_data.py`.

To keep test plot servers away from your normal one, set
`HIPERCAM_PLOT_DIR` to a fresh (short) directory, and
`QT_QPA_PLATFORM=offscreen` to keep windows off the screen.

Notes on the baselines:

* In `images.png` the thick window boxes and text in the CCD 2 panel are a
  PGPLOT state leak (line width 5 set when drawing apertures is never
  reset), not intended styling. CCD 1 shows the intended look.
