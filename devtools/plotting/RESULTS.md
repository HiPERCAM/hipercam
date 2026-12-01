# Plotting benchmark results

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
| pyqtgraph server: time until on screen | 16.6 ms (60 fps, display-limited) | 36 ms |
| pyqtgraph server, OpenGL on: time until on screen | 16.7 ms | 45 ms |
| pyqtgraph in-process: time per frame | 10 ms | 13 ms |

With the server, the program only pays for copying the image and queueing
it; drawing happens in parallel in the server, which skips frames it
cannot keep up with. The macOS compositor syncs drawing to the display
(60 Hz here) whatever the vsync setting.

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
