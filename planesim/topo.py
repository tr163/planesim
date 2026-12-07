"""Stress-guided topology / lightening operations.

Two reliable operations (validated on S-shaped arm plates):

* ``stress_lighten``  — place void slots at lowest-stress valid spots and grow
  them until the target removed-area fraction is reached.
* ``add_principal_bridges`` — inside the largest lightening voids, add thin
  material ribs that follow the principal-stress (sigma1) direction, optionally
  curved. This raises stiffness back after aggressive lightening.

Note: full density-based SIMP/BESO was trialled on this class of geometry and
was unstable (volume collapse / fragmentation); the stress-guided methods here
are the dependable path. The algorithms are geometric, so they always produce
a valid, laser-cuttable polygon.
"""
import math
import numpy as np
from shapely.geometry import Point, Polygon, LineString
from shapely.ops import unary_union
from scipy.interpolate import RegularGridInterpolator


def stress_lighten(part, field, target_removed, margin=5.0, void_L=20.0, void_W=7.0,
                   clear=4.0, mat_area=None):
    """Place rounded slots at lowest-stress spots, grow until target removal.

    ``target_removed`` is a fraction (0..1) of *mat_area* (default part.area).
    Returns (new_part, voids, achieved_removed).
    """
    if mat_area is None:
        mat_area = part.area
    target = target_removed * mat_area
    zone = part.buffer(-margin, join_style=1).buffer(0)
    if zone.is_empty or zone.area < 0.02 * part.area:
        for marg in (margin * 0.6, margin * 0.4, 2.5, 1.5):
            z = part.buffer(-marg, join_style=1).buffer(0)
            if not z.is_empty and z.area > 0.02 * part.area:
                zone = z
                margin = marg
                break
    if zone.is_empty or zone.area <= 0.0:
        return part, [], 0.0
    zone_in = zone.buffer(-0.3)
    fVM = RegularGridInterpolator((field["gy"], field["gx"]), field["VM"],
                                  bounds_error=False, fill_value=np.nan)
    fTH = RegularGridInterpolator((field["gy"], field["gx"]), field["TH"],
                                  bounds_error=False, fill_value=np.nan)

    def vmat(x, y):
        v = fVM(np.array([y, x]))[0]
        return v if np.isfinite(v) else 1e9

    def theta(x, y):
        t = fTH(np.array([y, x]))[0]
        return t if np.isfinite(t) else 0.0

    cand = []
    x0, y0, x1, y1 = part.bounds
    for cx in np.arange(x0, x1, 4.0):
        for cy in np.arange(y0, y1, 4.0):
            if zone_in.contains(Point(cx, cy)):
                cand.append((vmat(cx, cy), cx, cy))
    cand.sort()

    voids = []
    for _, cx, cy in cand:
        th = theta(cx, cy)
        dx, dy = math.cos(th), math.sin(th)
        st = LineString([(cx-void_L/2*dx, cy-void_L/2*dy),
                         (cx+void_L/2*dx, cy+void_L/2*dy)]).buffer(
            void_W/2, cap_style=1, join_style=1)
        if not zone_in.contains(st):
            continue
        if voids and st.distance(unary_union(voids)) < clear:
            continue
        voids.append(st)
    if not voids:
        return part, [], 0.0

    def build(vs):
        p2 = part.difference(unary_union(vs)).buffer(0)
        if p2.geom_type == "MultiPolygon":
            p2 = max(p2.geoms, key=lambda g: g.area)
        return p2, 1 - p2.area / mat_area

    p2, rem = build(voids)
    if rem < target_removed:
        lo, hi = 0.0, max(2.0, void_W)
        for _ in range(16):
            mid = (lo + hi) / 2
            trial = [v.buffer(mid, join_style=1).intersection(zone) for v in voids]
            trial = [v for v in trial if (not v.is_empty and v.geom_type == "Polygon")]
            _, r = build(trial)
            if r < target_removed:
                lo = mid
            else:
                hi = mid
        grown = [v.buffer(hi, join_style=1).intersection(zone) for v in voids]
        grown = [v for v in grown if (not v.is_empty and v.geom_type == "Polygon")]
        if grown:
            p2, rem = build(grown)
    return p2, voids, rem


def _trace_void(v, theta_fn, x, y, sgn, h=1.0, maxs=400):
    pts = [(x, y)]
    for _ in range(maxs):
        a = theta_fn(x, y)
        xn, yn = x + h*math.cos(a)*sgn, y + h*math.sin(a)*sgn
        if not v.contains(Point(xn, yn)):
            break
        x, y = xn, yn
        pts.append((x, y))
    return pts


def add_principal_bridges(part, field, n_voids=10, width=2.0, curved=True,
                          skip_centers=None, skip_r=0.0, min_area=4.0):
    """Add sigma1-aligned thin ribs inside the largest lightening voids.

    ``skip_centers`` / ``skip_r`` protect mounting features (bolt holes / bore).
    Returns (new_part, ribs).
    """
    fTH = RegularGridInterpolator((field["gy"], field["gx"]), field["TH"],
                                  bounds_error=False, fill_value=np.nan)

    def theta_fn(x, y):
        t = fTH(np.array([y, x]))[0]
        return t if np.isfinite(t) else 0.0

    allv = [Polygon(r.coords) for r in part.interiors]

    def is_skip(v):
        if not skip_centers:
            return False
        c = v.centroid
        return any(math.hypot(c.x - sx, c.y - sy) < skip_r for sx, sy in skip_centers)

    light = sorted([v for v in allv if v.area >= min_area and not is_skip(v)],
                   key=lambda v: -v.area)[:n_voids]
    ribs = []
    for v in light:
        c = v.centroid
        if not v.contains(c):
            c = v.representative_point()
        if curved:
            pa = _trace_void(v, theta_fn, c.x, c.y, -1)
            pb = _trace_void(v, theta_fn, c.x, c.y, +1)
            P = pa[::-1] + pb
        else:
            th = theta_fn(c.x, c.y)
            dx, dy = math.cos(th), math.sin(th)
            bb = v.bounds
            L = math.hypot(bb[2]-bb[0], bb[3]-bb[1]) * 1.2 + width
            P = [(c.x - L*dx, c.y - L*dy), (c.x + L*dx, c.y + L*dy)]
        if len(P) < 2:
            continue
        rib = LineString(P).buffer(width/2, cap_style=1, join_style=1).intersection(v)
        if not rib.is_empty:
            ribs.append(rib)
    if not ribs:
        return part, []
    rib_u = unary_union(ribs)
    holes = []
    for v in allv:
        nv = v if is_skip(v) else v.difference(rib_u).buffer(0)
        if nv.is_empty:
            continue
        gs = [nv] if nv.geom_type == "Polygon" else [
            g for g in getattr(nv, "geoms", []) if g.geom_type == "Polygon"]
        for g in gs:
            if g.area > 2:
                holes.append(list(g.exterior.coords))
    p2 = Polygon(list(part.exterior.coords), holes).buffer(0)
    if p2.geom_type == "MultiPolygon":
        p2 = max(p2.geoms, key=lambda g: g.area)
    return p2, ribs


# ---------------------------------------------------------- grow existing holes
def _vmat(field):
    fVM = RegularGridInterpolator((field["gy"], field["gx"]), field["VM"],
                                  bounds_error=False, fill_value=np.nan)

    def f(x, y):
        v = fVM(np.array([y, x]))[0]
        return float(v) if np.isfinite(v) else 0.0
    return f


def _hole_mean_vm(v, vmat, offset=2.0):
    """Mean von Mises in the material a little outside a hole (local stress)."""
    vals = []
    c = v.centroid
    coords = list(v.exterior.coords)[:-1]
    for i in range(len(coords)):
        p = np.array(coords[i])
        p2 = np.array(coords[(i + 1) % len(coords)])
        d = p2 - p
        L = np.linalg.norm(d)
        if L < 1e-9:
            continue
        n = np.array([-d[1], d[0]]) / L
        if np.dot(n, p - np.array([c.x, c.y])) < 0:
            n = -n
        q = p + offset * n
        vals.append(vmat(q[0], q[1]))
    return float(np.mean(vals)) if vals else 0.0


def enlarge_low_stress_holes(part, field, target_removed, body_max=None, skin=3.0,
                            vm_frac=0.30, max_grow=4.0, min_area=4.0, max_area=600.0):
    """Remove material by growing low-stress lightening holes.

    Designed for already-topologically-optimized (hole-rich) parts where
    placing new voids would erode thin ribs. Functional holes (fitted radius
    <= 3.5 mm, e.g. M4/M5/Ø5.5) and large bores (area > max_area) are protected.

    Returns (new_part, n_eligible, grow_mm, removed_fraction).
    """
    if body_max is None:
        body_max = float(np.nanmax(field["VM"]))
    vmat = _vmat(field)
    outer = Polygon(part.exterior.coords)
    inner_limit = outer.buffer(-skin).buffer(0)
    if inner_limit.is_empty:
        inner_limit = outer

    holes = [Polygon(r.coords) for r in part.interiors]
    eligible = []
    for h in holes:
        A = abs(h.area)
        if A < min_area or A > max_area:
            continue
        # protect small functional holes: fit radius
        coords = np.array(h.exterior.coords[:-1], float)
        x, y = coords[:, 0], coords[:, 1]
        try:
            M = np.c_[2*x, 2*y, np.ones(len(x))]
            b = x*x + y*y
            sol, *_ = np.linalg.lstsq(M, b, rcond=None)
            cx, cy, c = sol
            r2 = c + cx*cx + cy*cy
            rfit = math.sqrt(r2) if r2 > 0 else 1e9
        except Exception:
            rfit = 1e9
        if rfit <= 3.5:
            continue
        if _hole_mean_vm(h, vmat) <= vm_frac * body_max:
            eligible.append(h)

    if not eligible:
        return part, 0, 0.0, 0.0

    def build(d):
        grown = unary_union([h.buffer(d, join_style=1) for h in eligible])
        grown = grown.intersection(inner_limit)
        if grown.is_empty:
            return part, 0.0, False
        p2 = part.difference(grown).buffer(0)
        if p2.geom_type == "MultiPolygon":
            return part, 0.0, False   # would fragment the part -> reject
        return p2, 1 - p2.area / part.area, True

    best = (part, 0, 0.0, 0.0)
    for d in np.linspace(0.0, max_grow, 25)[1:]:
        p2, rem, ok = build(float(d))
        if not ok:
            break
        best = (p2, len(eligible), float(d), rem)
        if rem >= target_removed:
            break
    return best
