# Plotting development tools

Scripts used while moving hipercam's PGPLOT plotting onto the pluggable
`hipercam.plotting` package. They are not installed with hipercam.

Run them from the repository root with `PYTHONPATH=.` so that the checkout
(rather than any installed copy of hipercam) is used.

* `scenarios.py` — renders the plotting scenarios of the tests (CCD images
  with overlays, a profile fit, light curves, reduce's plots) through
  `hipercam.plotting` with any backend.
* `bench_plotting.py` — timings of the backends (pgplot, pyqtgraph via the
  plot server, pyqtgraph in-process), now also the opt-in tests
  `hipercam/tests/plotting/perf_test.py` (`pytest -m perf`). Results,
  including those of the original PGPLOT code, are summarised in
  `RESULTS.md`.

The scenarios and the synthetic data for both live in
`hipercam/tests/plotting/data.py`.

To keep test plot servers away from your normal one, set
`HIPERCAM_PLOT_DIR` to a fresh (short) directory, and
`QT_QPA_PLATFORM=offscreen` to keep windows off the screen.

The PGPLOT reference renders and the scripts that made and compared them,
and the drawing benchmarks of the Qt backend's former image and light-curve
modes, are in the git history up to `f76b286`.
