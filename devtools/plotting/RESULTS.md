# Plotting benchmark results

## Light curves: December 2026 rerun

Measured on an Apple Silicon Mac on external power with Python 3.13,
pyqtgraph 0.14.0, numpy 2.4.2, and raster rendering. Qt 5 was 5.15.18
via PyQt5; Qt 6 was 6.12.1 via PySide6. Both used the same checkout
(`d1d9cae`) and the current stride sampling.

`bench_draw_lc.py` draws five series across five panels, adding one point
per series per update. The table shows medians of three alternating runs;
each run reports median flush and paint times over 40 updates.

| Points per series | Qt 5 flush | Qt 5 paint | Qt 6 flush | Qt 6 paint |
|---:|---:|---:|---:|---:|
| 1,000 | 0.39 ms | 2.37 ms | 0.47 ms | 3.47 ms |
| 10,000 | 0.98 ms | 7.72 ms | 1.05 ms | 8.25 ms |
| 50,000 | 2.97 ms | 8.51 ms | 3.07 ms | 10.03 ms |

`bench_plotting.py`'s synthetic `ReductionPlotter` light-curve benchmark,
run through an isolated plot server, sent 10,000 updates as fast as
possible. Median times over three alternating runs were:

| | Qt 5 | Qt 6 |
|---|---:|---:|
| Client sends updates | 1.55 s | 1.55 s |
| Until pending updates are drawn | 1.70 s | 1.86 s |

The server can coalesce updates, so these totals do not represent a full
paint for each update. They exclude the rest of the reduction pipeline.
One Qt 6 in-process run took 1.56 s through the final synchronization.

The earlier 50,000-point result below (3.7 ms flush, 4.6 ms paint) used
min/max decimation. To isolate the sampling change, three alternating Qt 5
runs temporarily substituted the old `SeriesView.redraw` algorithm into
the current checkout, without changing files:

| Sampling | Flush | Paint |
|---|---:|---:|
| Previous min/max | 3.44 ms | 4.19 ms |
| Current stride | 2.97 ms | 8.47 ms |

Stride sampling can draw more points and error bars, but avoids showing
the widened noise envelope produced by min/max sampling. The comparison
substituted the drawing algorithm only; it is not a full historical
checkout comparison.

## Earlier measurements

Measured on an Apple Silicon Mac (macOS, Python 3.13, Qt 5.15 via PyQt5,
pyqtgraph 0.14) with `bench_pgplot_original.py` and `bench_plotting.py`.
Image tests show full-frame HiPERCAM-sized CCDs (2048 x 1024, four
1024 x 512 windows); percentile computation is excluded (see note).
Light-curve tests run the reduce plotting (`ReductionPlotter`) with two
light curves plus position, transmission and seeing panels, one frame per
update.

## Images

| | 1 CCD | 5 CCDs |
|---|---|---|
| PGPLOT, real `/xs` window: time per frame (blocks the program) | 32 ms | 25 ms |
| pyqtgraph server: program's cost per frame | 1.4 ms | 3.9 ms |
| pyqtgraph server: time until on screen | 9.2 ms (16.6 ms with ImageItem) | 31 ms (36 ms with ImageItem) |
| pyqtgraph server, OpenGL on, ImageItem: time until on screen | 16.7 ms | 45 ms |
| pyqtgraph in-process, ImageItem: time per frame | 10 ms | 13 ms |

With the server, the program only pays for copying the image and queueing
it; drawing happens in parallel in the server, which skips frames it
cannot keep up with. With 5 full-frame CCDs the time is now dominated by
moving 40 MB per frame to the server.

The 5-CCD PGPLOT figure is lower than the 1-CCD one because PGPLOT only
draws at device resolution, and five panels are smaller.

## Light curves

| | per update | redraw when limits change |
|---|---|---|
| PGPLOT `/xs` | 0.06 - 0.11 ms | up to 26 ms (grows with points) |
| pyqtgraph server (program's cost) | 0.06 - 0.2 ms, flat up to 100,000 points per series | none (limits are just set) |
| pyqtgraph in-process | 4 ms (1,000 pts) to 18 ms (10,000 pts) | |

10,000 updates sent as fast as possible were all drawn by the server
2.9 s after the first; 100,000 updates (10,000 per second, far beyond any
real use) took 27 s to draw while the program sent them in 10.5 s.

## Fast image and point items

Techniques taken from an earlier benchmark of candidate backends
(`plot_bench/bench_display.py`, "pyqtgraph-fast"): convert float images
straight to ARGB32 with a parallel kernel into a buffer wrapped by a
QImage, and draw light curves without pyqtgraph's per-point scatter
machinery. The conversion kernel is C++ (`hipercam/plotting/display.cpp`,
pybind11 and std::thread, like hipercam's other extensions). Measured with `bench_draw.py` / `bench_draw_lc.py` on a Retina
display (device pixel ratio 2), drawing only (no server), medians:

| image frame (update + paint) | ImageItem | FastImageItem | FastImageItem, every pixel |
|---|---|---|---|
| 1 CCD, raster | 8.8 ms | 4.2 ms | 4.1 ms |
| 1 CCD, OpenGL | 7.8 ms | 4.4 ms | 4.4 ms |
| 5 CCDs, raster | 17.7 ms | 5.0 ms | 6.4 ms |
| 5 CCDs, OpenGL | 19.6 ms | 8.6 ms | 16.4 ms |

With the final C++ conversion kernel: 1 CCD 4.0 ms, 5 CCDs 4.2 ms
(raster).

FastImageItem samples every n-th pixel down to the screen resolution (as
PGPLOT's pggray did) rather than averaging. The conversion itself, for a
2048 x 1024 image:

| every n-th pixel | C++ (used) | numpy (fallback) |
|---|---|---|
| 1 | 0.15 ms | 7.4 ms |
| 2 | 0.21 ms | 1.5 ms |
| 4 | 0.09 ms | 0.34 ms |

Light curves, reduce layout (5 panels, 5 series), one point added per
series per update, at 50,000 points per series:

| | update | paint |
|---|---|---|
| ScatterPlotItem (before) | 41 ms | 7.8 ms |
| dots: QPainter.drawPoints, round pen | 3.8 ms | 10.8 ms |
| lines: PlotCurveItem | 3.3 ms | 8.9 ms |
| dots: pixmap stamped with drawPixmapFragments (default) | 3.7 ms | 4.6 ms |

These measurements used min/max decimation of the visible range to about
one bucket per device pixel column. Through the server, 10,000 updates sent
as fast as possible were drawn as fast as they were sent (1.55 s,
previously 2.9 s).

In these tests OpenGL was again no faster than raster drawing on macOS.

## OpenGL

On macOS OpenGL (which runs on Metal) was slower than Qt's raster drawing
in every test, so it is off by default there. It is on by default on other
platforms with a local display, but has not been benchmarked on Linux or
Windows: set `HIPERCAM_PLOT_OPENGL=0` / `1` to compare.

## Socket buffers

Sending an 8 MB image over a Unix socket with the default macOS socket
buffers (8 kB) took 24 ms; with 4 MB buffers, 3.7 ms. The client and
server enlarge their buffers accordingly.

## Not plotting

Computing percentile intensity limits takes ~20 ms per full-frame CCD
(`CCD.percentile`), more than any of the plotting above. It is unchanged by
this work; computing percentiles from a subsample of pixels would be the
next speed-up.
