# Plan: merging `plotting_experiment` after `remove_pgplot` lands on master

Temporary notes; delete when done, don't commit.

## Outcome

| Uses `hipercam.plotting` (pyqtgraph server) | Uses matplotlib (`remove_pgplot`) |
|---|---|
| `reduce` (+ `reduction.py`), `rtplot`, `nrtplot` (alias of `rtplot`) | `hplot`, `aligntool`, `ftargets`, `redanal`, `setaper`, `setdefect`, `setfringe`, `psfaper`, `flagcloud`, … |

`reduce` keeps master's command line plus a hidden `cmap`.

## After `remove_pgplot` is on master

### 1. Merge (not rebase: this branch is pushed)

```
git checkout plotting_experiment
git fetch origin
git merge origin/master
```

Expect 8 conflicts. Here `--ours` = `plotting_experiment`, `--theirs` = master:

```
git checkout --ours   hipercam/reduction.py hipercam/scripts/{reduce,rtplot,nrtplot}.py
git checkout --theirs hipercam/scripts/{hplot,aligntool,ftargets,redanal}.py
git add hipercam/reduction.py hipercam/scripts/{reduce,rtplot,nrtplot,hplot,aligntool,ftargets,redanal}.py
```

Everything else merges without conflicts: from master, `mpl.py`,
`cline.py`, `setaper` etc. and `ccd`/`group`; from this branch, the `pgp.py`
deletion, `hipercam/plotting/` and `genred`.

### 2. Fixes needed in the merge commit

- `hipercam/scripts/hplot.py`:
  - `from hipercam.scripts.nrtplot import Pfit` → `from hipercam.fitting import Fpar`
  - `Pfit(` → `Fpar(` (one call, in the space-bar fit handler)
  - `Fpar.fit` returns `self` as the first item of `results`, so add a leading
    `_,` where the `'r'` key handler unpacks `results`
    (`(_, radius, pixel_value, _, vmin, vmax, radius_fit, fit) = results`).
  - if `dpi` was not fixed upstream, register it here.
- `hipercam/tests/plotting_test.py`, `test_hplot`: matplotlib `hplot` treats
  `/null` as a file name. Use
  `"device=syn.png", ..., "\\"` (drop `width`/`height`) and
  `self.assertTrue(os.path.exists("syn.png"))`.
- `hipercam/tests/image_benchmark.py`: remove the `pgp` mode (the `trm.pgplot`
  import, `setup_implot`, `update_implot`, the `pgp` branches in `main`, and
  the PGPLOT timing and printouts at the end), leaving no-plot vs matplotlib.

### 3. Check, then commit the merge

```
git grep -nE "trm.pgplot|hcam\.pgp|hipercam\.pgp|scripts\.nrtplot import" -- hipercam \
  | grep -v plotting/backends/pgplot_.py            # expect only plotting_test.py's optional import
python setup.py build_ext --inplace
PYTHONPATH=. QT_QPA_PLATFORM=offscreen MPLBACKEND=Agg HIPERCAM_PLOT_DIR=$(mktemp -d /tmp/hcX.XXXX) \
  python -m pytest -q hipercam/tests/plotting_test.py
python -m hipercam.plotting.qt.server --stop
python -c "import hipercam.scripts.hplot, hipercam.scripts.aligntool, hipercam.scripts.ftargets"
git commit
```

A trial of this merge, with `Pfit(Fpar)` subclassed in `hplot` instead of the
`Fpar.plot` change in `fitting.py`, imported every script and passed all 53
plotting tests.

### 4. Follow-up commit

- `rtplot.py`, `reduce.py`: `from trm.cline import Cline` →
  `from hipercam.cline import Cline`, to pick up `remove_pgplot`'s Ctrl-C fix
  (`checkflags.py` from master still uses `trm.cline` too).

### 5. On-screen checks (not covered by the tests)

- `hplot` on screen: space-bar fit, then `r` for the radial profile.
- `reduce` with `cmap=viridis` on screen.
