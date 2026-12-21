"""
Renders the plotting scenarios of hipercam/tests/plotting/data.py (CCD
images with overlays, a profile fit, light curves, reduce's plots) with any
backend:

    PYTHONPATH=. python devtools/plotting/scenarios.py BACKEND OUTDIR [EXT] [names...]

e.g. 'pgplot /tmp/out png' or 'pyqtgraph /tmp/out png'.
"""

import os
import sys

from hipercam.tests.plotting.data import SCENARIOS

if __name__ == "__main__":
    backend, outdir = sys.argv[1], sys.argv[2]
    ext = sys.argv[3] if len(sys.argv) > 3 else "png"
    names = sys.argv[4:] or list(SCENARIOS)
    os.makedirs(outdir, exist_ok=True)
    for name in names:
        for fig in SCENARIOS[name](backend, os.path.join(outdir, f"{name}.{ext}")):
            fig.close()
        print("done", name)
