"""
Conversion of hipercam objects (apertures, defects) into drawing
primitives. This mirrors exactly what hipercam's original PGPLOT routines
(pAper, pDefect) drew.
"""

from .. import defect as _defect
from .. import utils
from ..core import HipercamError
from .primitives import Polyline, Circle, Arrow, Markers, Text
from .style import Params, Symbol, LineStyle

import numpy as np

__all__ = (
    "aperture",
    "ccd_apertures",
    "defect",
    "ccd_defects",
    "fringe_pair",
    "ccd_fringe_pairs",
)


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

    ci = P["aper.reference.ci"] if aper.ref else P["aper.target.ci"]
    prims.append(Circle(aper.x, aper.y, aper.rtarg, ci, lw, ls))

    sci = ci if aper.ref else P["aper.sky.ci"]
    prims.append(Circle(aper.x, aper.y, aper.rsky1, sci, lw, ls))
    prims.append(Circle(aper.x, aper.y, aper.rsky2, sci, lw, ls))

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
        prims.append(Arrow(p1.x, p1.y, p1.x + v.x, p1.y + v.y, P["aper.link.ci"], lw))

    # dashed lines to the centres of masks, indicated with circles
    for xoff, yoff, r in aper.mask:
        ci = P["aper.mask.ci"]
        prims.append(
            Polyline(
                np.array([aper.x, aper.x + xoff]),
                np.array([aper.y, aper.y + yoff]),
                ci, lw, LineStyle.DASHED,
            )
        )
        prims.append(Circle(aper.x + xoff, aper.y + yoff, r, ci, lw, LineStyle.DASHED))

    # dashed lines to the centres of extra apertures, indicated with circles
    for xoff, yoff in aper.extra:
        ci = P["aper.extra.ci"]
        prims.append(
            Polyline(
                np.array([aper.x, aper.x + xoff]),
                np.array([aper.y, aper.y + yoff]),
                ci, lw, LineStyle.DASHED,
            )
        )
        prims.append(
            Circle(aper.x + xoff, aper.y + yoff, aper.rtarg, ci, lw, LineStyle.DASHED)
        )

    if label != "":
        prims.append(
            Text(aper.x - aper.rsky2, aper.y - aper.rsky2, label, P["aper.label.ci"],
                 P["aper.label.ch"], 0.0, 1.0, lw)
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
    ci = P["defect.moderate.ci"] if moderate else P["defect.severe.ci"]

    if isinstance(dfct, _defect.Point):
        if not (moderate or severe):
            return []
        ch = P["defect.point.moderate.ch"] if moderate else P["defect.point.severe.ch"]
        return [Markers(np.array([dfct.x]), np.array([dfct.y]), Symbol.FILLED_CIRCLE, ch, ci)]

    elif isinstance(dfct, _defect.Line):
        if not (moderate or severe):
            return []
        ls = LineStyle.DASHED if moderate else LineStyle.SOLID
        return [
            Polyline(np.array([dfct.x1, dfct.x2]), np.array([dfct.y1, dfct.y2]), ci, 1, ls)
        ]

    elif isinstance(dfct, _defect.Hot):
        ch = P["defect.hot.moderate.ch"] if moderate else P["defect.hot.severe.ch"]
        return [Text(dfct.x, dfct.y, f"{int(round(dfct.rate))}", ci, ch, 0.0, 0.5)]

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
                key = (prim.symbol, prim.ch, prim.ci)
                points.setdefault(key, ([], []))
                points[key][0].append(prim.x[0])
                points[key][1].append(prim.y[0])
            else:
                prims.append(prim)
    for (symbol, ch, ci), (xs, ys) in points.items():
        prims.append(Markers(np.array(xs), np.array(ys), symbol, ch, ci))
    return prims


def fringe_pair(fpair):
    """Primitives representing a :class:`hipercam.fringe.FringePair`: a thick
    line joining the two points, with the points marked."""
    P = Params
    x = np.array([fpair.x1, fpair.x2], dtype=float)
    y = np.array([fpair.y1, fpair.y2], dtype=float)
    return [
        Polyline(x, y, P["fringe.line.ci"], P["fringe.lw"]),
        Markers(x, y, Symbol.FILLED_CIRCLE, P["fringe.end.ch"], P["fringe.end.ci"]),
    ]


def ccd_fringe_pairs(ccd_fpair):
    """Primitives for all the pairs of a :class:`hipercam.fringe.CcdFringePair`."""
    prims = []
    for fpair in ccd_fpair.values():
        prims += fringe_pair(fpair)
    return prims
