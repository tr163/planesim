"""DXF geometry import for flat plates / sheet-metal parts.

A part is a Shapely Polygon: one outer boundary + interior holes (lightening
holes, bores, bolt holes). read_dxf flattens DXF curves and reconstructs the
material region from the outermost face.
"""
import math
import numpy as np
import ezdxf
from ezdxf import path as ezpath
from shapely.geometry import LineString, Polygon
from shapely.ops import unary_union, polygonize
import shapely


def read_dxf(path, region=None):
    """Return (material Polygon, circles [(cx,cy,r)], faces).

    Auto-crops to the part using the bounding box of circle entities when
    ``region`` (x0, x1, y0, y1) is not given.
    """
    msp = ezdxf.readfile(path).modelspace()
    ents = []
    for e in msp:
        if e.dxftype() not in ("LINE", "ARC", "CIRCLE", "SPLINE", "LWPOLYLINE", "POLYLINE"):
            continue
        try:
            pts = [(v.x, v.y) for v in ezpath.make_path(e).flattening(0.2)]
        except Exception:
            continue
        if len(pts) >= 2:
            ents.append((e, pts))

    rawc = []
    for e, pts in ents:
        if e.dxftype() == "CIRCLE":
            c = e.dxf.center
            rawc.append((c.x, c.y, e.dxf.radius))
    if region is None and rawc:
        xs = [c[0] for c in rawc]
        ys = [c[1] for c in rawc]
        R = max(20.0, max(c[2] for c in rawc) * 1.2)
        region = (min(xs) - R, max(xs) + R, min(ys) - R, max(ys) + R)

    def keep(pts):
        if region is None:
            return True
        x0, x1, y0, y1 = region
        return any(x0 <= x <= x1 and y0 <= y <= y1 for x, y in pts)

    lines, circles = [], []
    for e, pts in ents:
        if not keep(pts):
            continue
        if e.dxftype() == "CIRCLE":
            c = e.dxf.center
            circles.append((c.x, c.y, e.dxf.radius))
        lines.append(LineString(pts))

    u = shapely.set_precision(unary_union(lines), 0.05)
    faces = list(polygonize(u))
    if not faces:
        raise ValueError("DXF 中未形成闭合轮廓（需要闭合外形/孔）")
    outer = unary_union(faces)
    holes = [p for p in faces if p.area < 0.5 * outer.area and p.within(outer)]
    part = outer.difference(unary_union(holes)).buffer(0)
    if part.geom_type == "MultiPolygon":
        part = max(part.geoms, key=lambda g: g.area)
    return part, circles, faces


def largest_circle(circles):
    if not circles:
        raise ValueError("no circles found")
    return max(circles, key=lambda c: c[2])


def auto_supports(part, circles, top_fraction=0.62, cluster_r=26.0):
    """Heuristic for cantilever-arm style parts.

    Returns dict(bore=(x,y,r), fixed_pts=[(x,y),...]).

    - bore/load end = largest circle
    - fixed end = cluster of small (<4 mm) circles in the upper band of the bbox
    For arbitrary parts pass explicit fixed/load points instead.
    """
    if not circles:
        raise ValueError("part has no circles; pass explicit supports")
    bore = largest_circle(circles)
    x0, y0, x1, y1 = part.bounds
    ythr = y0 + top_fraction * (y1 - y0)
    cand = [c for c in circles
            if c[2] < 4.0 and c[1] > ythr
            and math.hypot(c[0] - bore[0], c[1] - bore[1]) > bore[2]]
    if not cand:
        cand = [c for c in circles if c[2] < 4.0 and c[1] > ythr]
    if not cand:
        raise ValueError("could not auto-detect fixed bolts; pass explicit points")
    # keep the dominant bolt radius (most common), dropping stray pin/lightening holes
    from collections import Counter
    mode_r = Counter(round(c[2], 1) for c in cand).most_common(1)[0][0]
    cand = [c for c in cand if abs(c[2] - mode_r) <= 0.35]
    cx = float(np.median([c[0] for c in cand]))
    cy = float(np.median([c[1] for c in cand]))
    bolts = [c for c in cand if math.hypot(c[0] - cx, c[1] - cy) < cluster_r]
    pts = [tuple(c[:2]) for c in bolts] or [(cx, cy)]
    return dict(bore=bore, fixed_pts=pts)
