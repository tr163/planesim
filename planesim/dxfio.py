"""DXF import/export + clean arc-ification.

Two export styles:

* ``write_polyline_dxf`` — dense, smoothed closed polylines (safe, large file).
* ``export_arc_dxf`` — each contour fitted with the *fewest* true arcs (bulge
  polylines) / CIRCLE for round holes; all entities closed, no open segments.
  Verified by re-reading the written DXF and measuring the material area.
"""
import math
import numpy as np
import ezdxf
from ezdxf import path as ezpath
from shapely.geometry import Polygon
from shapely.ops import unary_union, polygonize
import shapely


# ---------------------------------------------------------------- smoothing
def _chaikin(P, it=1):
    P = np.asarray(P, float)
    for _ in range(it):
        Q = np.empty((2 * len(P), 2))
        Q[0::2] = 0.75 * P + 0.25 * np.roll(P, -1, axis=0)
        Q[1::2] = 0.25 * P + 0.75 * np.roll(P, -1, axis=0)
        P = Q
    return P


def _resample(P, step=0.4):
    P = np.asarray(P, float)
    if np.allclose(P[0], P[-1]):
        P = P[:-1]
    P = np.vstack([P, P[0]])
    d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    L = d[-1]
    s = np.arange(0, L, step)
    return np.c_[np.interp(s, d, P[:, 0]), np.interp(s, d, P[:, 1])]


def _smooth_ring(P, r=0.8, simp=0.12):
    poly = Polygon(P)
    v = poly.buffer(-r, join_style=1).buffer(r, join_style=1)
    if v.is_empty or v.geom_type != "Polygon":
        v = poly
    v = v.simplify(simp)
    return np.array(v.exterior.coords)[:-1]


def _chaikin_simplify(P, it, tol):
    Q = _chaikin(np.asarray(P, float), it)
    return np.array(Polygon(Q).simplify(tol).exterior.coords)[:-1]


# ---------------------------------------------------------------- arc fitting
def _fit_circle(P):
    x, y = P[:, 0], P[:, 1]
    A = np.c_[2*x, 2*y, np.ones(len(x))]
    b = x*x + y*y
    sol, *_ = np.linalg.lstsq(A, b, rcond=None)
    cx, cy, c = sol
    r2 = c + cx*cx + cy*cy
    return (cx, cy, math.sqrt(r2)) if r2 > 0 else None


def _circle_of(P, rmin=0.5, rmax=60.0, small_tol=0.22, large_tol=0.08):
    fc = _fit_circle(P)
    if fc is None:
        return None
    cx, cy, r = fc
    if not (rmin < r < rmax):
        return None
    dev = np.max(np.abs(np.hypot(P[:, 0]-cx, P[:, 1]-cy) - r))
    if not ((r <= 6.0 and dev <= small_tol) or (r > 6.0 and dev <= large_tol)):
        return None
    # reject polygons whose corners merely lie on a circumcircle (e.g. rectangles):
    # a true round hole must also have area ~= pi r^2
    pa = abs(Polygon(P).area)
    ca = math.pi * r * r
    if ca <= 0 or abs(pa - ca) > 0.10 * ca:
        return None
    return (cx, cy, r)


def _line_dev(P, p1, p2):
    d = p2 - p1
    L = np.linalg.norm(d)
    if L < 1e-9:
        return np.max(np.linalg.norm(P - p1, axis=1))
    n = np.array([-d[1], d[0]]) / L
    return np.max(np.abs((P - p1) @ n))


def _fit_greedy(P, tol=0.10, maxsweep=math.radians(150), corner=math.radians(45)):
    P = np.asarray(P, float)
    if np.allclose(P[0], P[-1]):
        P = P[:-1]
    n = len(P)
    if n < 3:
        return None
    E = np.vstack([P, P[0]])
    segs = []
    i = 0
    while i < n:
        best = None
        bestj = i + 1
        j = i + 1
        while j <= n:
            win = E[i:j+1]
            mm = len(win)
            if mm == 2:
                best = ("line", win[0].copy(), win[1].copy(), None)
                bestj = j
                j += 1
                continue
            # never fit an arc across a sharp corner -> keep corners as line joints
            ch = np.diff(win, axis=0)
            ca = np.unwrap(np.arctan2(ch[:, 1], ch[:, 0]))
            if np.any(np.abs(np.diff(ca)) > corner):
                break
            fc = _fit_circle(win)
            ok = False
            cand = None
            if fc is not None:
                cx, cy, r = fc
                if r > 1e5:
                    if _line_dev(win, win[0], win[-1]) <= tol:
                        cand = ("line", win[0].copy(), win[-1].copy(), None)
                        ok = True
                else:
                    dev = np.max(np.abs(np.hypot(win[:, 0]-cx, win[:, 1]-cy) - r))
                    ang = np.unwrap(np.arctan2(win[:, 1]-cy, win[:, 0]-cx))
                    dinc = np.diff(ang)
                    mono = np.all(dinc >= -1e-7) or np.all(dinc <= 1e-7)
                    if dev <= tol and mono and abs(ang[-1]-ang[0]) <= maxsweep:
                        cand = ("arc", win[0].copy(), win[-1].copy(), win[mm//2].copy())
                        ok = True
            if not ok:
                break
            best = cand
            bestj = j
            j += 1
        if best is None:
            w = E[i:i+3]
            fc = _fit_circle(w)
            if fc is None or fc[2] > 1e5:
                best = ("line", E[i].copy(), E[i+1].copy(), None)
            else:
                best = ("arc", E[i].copy(), E[i+2].copy(), E[i+1].copy())
            bestj = i + 2
        segs.append(best)
        i = bestj
        if i >= n:
            break
    return segs


def _bulge3(p1, pm, p2):
    ax, ay = p1
    bx, by = pm
    cx, cy = p2
    d0 = 2 * (ax*(by-cy) + bx*(cy-ay) + cx*(ay-by))
    if abs(d0) < 1e-12:
        return 0.0
    ux = ((ax*ax+ay*ay)*(by-cy) + (bx*bx+by*by)*(cy-ay) + (cx*cx+cy*cy)*(ay-by)) / d0
    uy = ((ax*ax+ay*ay)*(cx-bx) + (bx*bx+by*by)*(ax-cx) + (cx*cx+cy*cy)*(bx-ax)) / d0
    a1 = math.atan2(ay-uy, ax-ux)
    am = math.atan2(by-uy, bx-ux)
    a2 = math.atan2(cy-uy, cx-ux)
    ccw = (a2 - a1) % (2*math.pi)
    th = ccw if ((am - a1) % (2*math.pi)) <= ccw else -(2*math.pi - ccw)
    return math.tan(th / 4.0)


def _segs_to_bulges(segs):
    V, B = [], []
    for s in segs:
        if s[0] == "line":
            V.append(tuple(s[1]))
            B.append(0.0)
        else:
            V.append(tuple(s[1]))
            B.append(_bulge3(s[1], s[3], s[2]))
    return V, B


def _flat_poly(V, B):
    doc = ezdxf.new()
    ms = doc.modelspace()
    ms.add_lwpolyline([(x, y, b) for (x, y), b in zip(V, B)], format="xyb", close=True)
    fp = [(v.x, v.y) for v in ezpath.make_path(ms[0]).flattening(0.04)]
    if len(fp) < 3:
        return None
    pg = Polygon(fp).buffer(0)
    return pg if not pg.is_empty else None


_LEVELS = {
    "faithful": dict(tolfrac=0.03, tolabs=0.3, relax=0.08, maxv=20),
    "balanced": dict(tolfrac=0.05, tolabs=0.4, relax=0.10, maxv=20),
    "simple":   dict(tolfrac=0.10, tolabs=0.8, relax=0.20, maxv=14),
}


def _candidates(P):
    P = np.array(P, float)
    yield ("fine", _smooth_ring(P, 0.8, 0.12), 0.10)
    yield ("med", _smooth_ring(P, 1.2, 0.25), 0.12)
    yield ("green", _chaikin_simplify(P, 2, 0.20), 0.10)
    yield ("green2", _chaikin_simplify(P, 1, 0.12), 0.08)
    yield ("green3", _chaikin_simplify(P, 3, 0.35), 0.15)
    yield ("med2", _smooth_ring(P, 1.5, 0.35), 0.16)
    yield ("dense", P, 0.06)


def _arcify_ring(P, A0, level="balanced"):
    cfg = _LEVELS[level]
    cands = []
    for how, Q, tol in _candidates(P):
        if Q is None or len(Q) < 3:
            continue
        segs = _fit_greedy(Q, tol)
        if segs is None:
            continue
        V, B = _segs_to_bulges(segs)
        if len(V) < 2:
            continue
        pg = _flat_poly(V, B)
        if pg is None or pg.area <= 0:
            continue
        cands.append((len(V), abs(pg.area - A0), V, B, how))
    if not cands:
        return None
    lim = max(cfg["tolfrac"] * A0, cfg["tolabs"])
    good = [c for c in cands if c[1] <= lim]
    if good:
        best = min(good, key=lambda c: c[0])
        if best[0] <= cfg["maxv"]:
            return best[2], best[3], best[4]
        lim2 = max(cfg["relax"] * A0, 1.0)
        good2 = [c for c in cands if c[1] <= lim2]
        if good2:
            b2 = min(good2, key=lambda c: c[0])
            return b2[2], b2[3], b2[4]
        return best[2], best[3], best[4]
    best = min(cands, key=lambda c: c[1])
    return best[2], best[3], best[4]


# ---------------------------------------------------------------- writers
def write_polyline_dxf(part, path, smooth=True, chaikin_iters=2, step=0.4):
    """Dense smoothed closed polylines on layers OUTLINE / VOID."""
    doc = ezdxf.new("R2010")
    doc.header["$INSUNITS"] = 4
    msp = doc.modelspace()

    def add(coords, layer):
        P = np.array(coords)[:-1]
        if smooth:
            P = _resample(_chaikin(P, chaikin_iters), step)
        msp.add_lwpolyline([(float(x), float(y)) for x, y in P], close=True,
                           dxfattribs={"layer": layer})

    add(part.exterior.coords, "OUTLINE")
    for r in part.interiors:
        add(r.coords, "VOID")
    doc.saveas(path)


def export_arc_dxf(part, path, level="balanced"):
    """Write a clean arc-ified DXF and verify it by re-reading.

    Returns dict(exterior_area, material_area, removed, n_voids, n_circles).
    """
    doc = ezdxf.new("R2010")
    doc.header["$INSUNITS"] = 4
    msp = doc.modelspace()

    def add_ring(P, layer, lvl):
        P = np.array(P, float)
        c = _circle_of(P)
        if c is not None:
            msp.add_circle((c[0], c[1]), c[2], dxfattribs={"layer": layer})
            return 1
        A0 = abs(Polygon(P).area)
        res = _arcify_ring(P, A0, lvl)
        if res is None:
            msp.add_lwpolyline([(float(x), float(y)) for x, y in P], close=True,
                               dxfattribs={"layer": layer})
            return 0
        V, B, how = res
        msp.add_lwpolyline([(x, y, b) for (x, y), b in zip(V, B)], format="xyb",
                           close=True, dxfattribs={"layer": layer})
        return 1

    add_ring(part.exterior.coords, "OUTLINE", "faithful")
    n_circ = 0
    n_void = 0
    for r in part.interiors:
        if abs(Polygon(r).area) < 0.5:
            continue
        n_void += 1
        n_circ += 1 if _circle_of(np.array(r.coords[:-1], float)) else 0
        add_ring(r.coords, "VOID", level)
    doc.saveas(path)
    m = measure_dxf(path)
    return dict(exterior_area=m["exterior_area"], material_area=m["material_area"],
                removed=m.get("removed"), n_voids=n_void, n_circles=n_circ)


def measure_dxf(path, reference_area=None):
    """Re-read a DXF and reconstruct the material polygon + area.

    Assumes one OUTLINE contour (polyline) and holes on any other layer.
    """
    msp = ezdxf.readfile(path).modelspace()
    ext = None
    holes = []
    for e in msp:
        try:
            pts = [(v.x, v.y) for v in ezpath.make_path(e).flattening(0.05)]
        except Exception:
            continue
        if len(pts) < 3:
            continue
        pg = Polygon(pts).buffer(0)
        if pg.is_empty:
            continue
        if e.dxf.layer == "OUTLINE":
            ext = pg if ext is None else unary_union([ext, pg]).buffer(0)
        else:
            holes.append(pg)
    if ext is None:
        raise ValueError("no OUTLINE contour found")
    mat = ext.difference(unary_union(holes)).buffer(0)
    if mat.geom_type == "MultiPolygon":
        mat = max(mat.geoms, key=lambda g: g.area)
    out = dict(exterior_area=ext.area, material_area=mat.area, part=mat, n_holes=len(holes))
    if reference_area:
        out["removed"] = 100 * (1 - mat.area / reference_area)
    return out


def flatten_part(path):
    """Reconstruct material polygon from any DXF (polygonize all closed loops)."""
    msp = ezdxf.readfile(path).modelspace()
    lines = []
    circles = []
    for e in msp:
        if e.dxftype() not in ("LINE", "ARC", "CIRCLE", "SPLINE", "LWPOLYLINE", "POLYLINE"):
            continue
        try:
            pts = [(v.x, v.y) for v in ezpath.make_path(e).flattening(0.05)]
        except Exception:
            continue
        if len(pts) < 2:
            continue
        if e.dxftype() == "CIRCLE":
            c = e.dxf.center
            circles.append((c.x, c.y, e.dxf.radius))
        from shapely.geometry import LineString
        lines.append(LineString(pts))
    u = shapely.set_precision(unary_union(lines), 0.03)
    faces = list(polygonize(u))
    if not faces:
        raise ValueError("no closed contour")
    outer = unary_union(faces)
    hs = [p for p in faces if p.area < 0.5 * outer.area and p.within(outer)]
    mat = outer.difference(unary_union(hs)).buffer(0)
    if mat.geom_type == "MultiPolygon":
        mat = max(mat.geoms, key=lambda g: g.area)
    return mat, circles
