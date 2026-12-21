"""
Conversion of hipercam objects (apertures, defects) into drawing
primitives: the one definition of how they look, used by every backend and
by the interactive tools (setaper, setdefect, ...). It follows what
hipercam's original PGPLOT routines (pAper, pDefect) drew, with the labels
on a box (Text.box), as the interactive tools have long drawn them.
"""

from .. import defect as _defect
from .. import utils
from ..core import HipercamError
from .primitives import Polyline, Circle, Arrow, Markers, Text
from .style import Params, Symbol, LineStyle

import numpy as np

__all__ = ("aperture", "ccd_apertures", "defect", "ccd_defects")


def aperture(aper, label="", ccdaper=None):
    """Primitives representing an :class:`hipercam.Aperture`.

    Arguments::

      aper : Aperture
         the aperture

      label : str
         label to write next to it

      ccdaper : CcdAper | None
         needed if the aperture is linked to another
    """
    P = Params
    lw = P["aper.lw"]
    prims = []

    # apertures of comparison stars used in a 'compo' are dash-dotted
    ls = LineStyle.DOT_DASH if getattr(aper, "compo", False) else LineStyle.SOLID

    col = P["aper.reference.col"] if aper.ref else P["aper.target.col"]
    prims.append(Circle(aper.x, aper.y, aper.rtarg, col, lw, ls))

    scol = col if aper.ref else P["aper.sky.col"]
    prims.append(Circle(aper.x, aper.y, aper.rsky1, scol, lw, ls))
    prims.append(Circle(aper.x, aper.y, aper.rsky2, scol, lw, ls))

    if aper.link != "":
        if ccdaper is None:
            raise ValueError("to plot a linked aperture, need to pass through an CcdAper")
        laper = ccdaper[aper.link]

        # arrow from the edge of one target aperture to the edge of the other
        p1 = utils.Vec2D(aper.x, aper.y)
        p2 = utils.Vec2D(laper.x, laper.y)
        v = p2 - p1
        uv = v.unit()
        r1 = aper.rtarg * uv
        r2 = laper.rtarg * uv
        v -= r1 + r2
        p1 += r1
        prims.append(Arrow(p1.x, p1.y, p1.x + v.x, p1.y + v.y, P["aper.link.col"], lw))

    # dashed lines to the centres of masks, indicated with circles
    for xoff, yoff, r in aper.mask:
        col = P["aper.mask.col"]
        prims.append(
            Polyline(
                np.array([aper.x, aper.x + xoff]),
                np.array([aper.y, aper.y + yoff]),
                col, lw, LineStyle.DASHED,
            )
        )
        prims.append(Circle(aper.x + xoff, aper.y + yoff, r, col, lw, LineStyle.DASHED))

    # dashed lines to the centres of extra apertures, indicated with circles
    for xoff, yoff in aper.extra:
        col = P["aper.extra.col"]
        prims.append(
            Polyline(
                np.array([aper.x, aper.x + xoff]),
                np.array([aper.y, aper.y + yoff]),
                col, lw, LineStyle.DASHED,
            )
        )
        prims.append(
            Circle(aper.x + xoff, aper.y + yoff, aper.rtarg, col, lw, LineStyle.DASHED)
        )

    if label != "":
        prims.append(
            Text(aper.x - aper.rsky2, aper.y - aper.rsky2, label, P["aper.label.col"],
                 P["aper.label.fs"], 0.0, 1.0, True, box=True)
        )

    return prims


def ccd_apertures(ccdaper):
    """Primitives for all apertures of a :class:`hipercam.CcdAper`."""
    prims = []
    for key, aper in ccdaper.items():
        prims += aperture(aper, key, ccdaper)
    return prims


def defect(dfct):
    """Primitives representing a :class:`hipercam.defect.Defect`."""
    P = Params
    moderate = dfct.severity == _defect.Severity.MODERATE
    severe = dfct.severity == _defect.Severity.SEVERE
    col = P["defect.moderate.col"] if moderate else P["defect.severe.col"]

    if isinstance(dfct, _defect.Point):
        if not (moderate or severe):
            return []
        ms = P["defect.point.moderate.ms"] if moderate else P["defect.point.severe.ms"]
        return [Markers(np.array([dfct.x]), np.array([dfct.y]), Symbol.FILLED_CIRCLE, ms, col)]

    elif isinstance(dfct, _defect.Line):
        if not (moderate or severe):
            return []
        ls = LineStyle.DASHED if moderate else LineStyle.SOLID
        return [
            Polyline(np.array([dfct.x1, dfct.x2]), np.array([dfct.y1, dfct.y2]), col, 1, ls)
        ]

    elif isinstance(dfct, _defect.Hot):
        fs = P["defect.hot.moderate.fs"] if moderate else P["defect.hot.severe.fs"]
        return [Text(dfct.x, dfct.y, f"{int(round(dfct.rate))}", col, fs, 0.0, 0.5, box=True)]

    else:
        raise HipercamError("Did not recognise Defect")


def ccd_defects(ccd_dfct):
    """Primitives for all the defects of a :class:`hipercam.defect.CcdDefect`.
    Point defects are combined into a few multi-point Markers for speed."""
    prims = []
    points = {}
    for dfct in ccd_dfct.values():
        for prim in defect(dfct):
            if isinstance(prim, Markers):
                key = (prim.symbol, prim.ms, prim.col)
                points.setdefault(key, ([], []))
                points[key][0].append(prim.x[0])
                points[key][1].append(prim.y[0])
            else:
                prims.append(prim)
    for (symbol, ms, col), (xs, ys) in points.items():
        prims.append(Markers(np.array(xs), np.array(ys), symbol, ms, col))
    return prims
