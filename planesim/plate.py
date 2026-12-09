"""Kirchhoff thin-plate bending FEA (Morley triangle) for OUT-OF-PLANE loads.

`planesim.fea` solves plane-stress (in-plane) problems.  When the load is
perpendicular to the plate face that model does not apply; this module solves
the biharmonic plate problem

    D * laplace^2(w) = q ,      D = E t^3 / (12 (1 - nu^2))

with a non-conforming quadratic triangle (Morley element).  DOFs: w at mesh
vertices, dw/dn at edge midpoints.  Valid for thin plates (t << span), i.e.
the sheet-metal / 5xxx-6xxx aluminium case.

Units: mm, N, MPa.
"""
import math
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from .mesh import mesh as _tri_mesh


# --------------------------------------------------------------------------- #
# element
# --------------------------------------------------------------------------- #
def _elem(p, E, nu, t):
    """Morley element for triangle p (3x2).

    Returns Ke (6x6), B (3x6) with kappa = B u_local, area.
    Local DOF order: [w1, w2, w3, dn_1, dn_2, dn_3], edge k = (k, k+1).
    """
    c = p.mean(axis=0)
    q = p - c                                   # centroidal coords
    e1, e2 = q[1] - q[0], q[2] - q[0]
    A = 0.5 * abs(e1[0] * e2[1] - e1[1] * e2[0])

    P = np.zeros((6, 6))
    for i in range(3):
        x, y = q[i]
        P[i] = (1.0, x, y, x * x, x * y, y * y)
    for k in range(3):
        a, b = q[k], q[(k + 1) % 3]
        d = b - a
        L = math.hypot(*d)
        nx, ny = d[1] / L, -d[0] / L            # outward normal of a CCW triangle
        x, y = 0.5 * (a + b)
        P[3 + k] = (0.0, nx, ny, 2 * nx * x, nx * y + ny * x, 2 * ny * y)

    Cm = np.array([[0, 0, 0, 2, 0, 0],
                   [0, 0, 0, 0, 0, 2],
                   [0, 0, 0, 0, 2, 0]], float)   # kappa = Cm @ a
    B = Cm @ np.linalg.inv(P)

    C = E / (1 - nu ** 2) * np.array([[1, nu, 0],
                                      [nu, 1, 0],
                                      [0, 0, (1 - nu) / 2]])
    Db = t ** 3 / 12.0 * C
    return A * (B.T @ Db @ B), B, A


# --------------------------------------------------------------------------- #
# assembly
# --------------------------------------------------------------------------- #
def assemble(verts, tris, t, E, nu):
    nv = len(verts)
    edges, elem_edges = {}, []
    for tri in tris:
        es = []
        for k in range(3):
            a, b = int(tri[k]), int(tri[(k + 1) % 3])
            key = (a, b) if a < b else (b, a)
            if key not in edges:
                edges[key] = len(edges)
            es.append((key, edges[key]))
        elem_edges.append(es)
    ne = len(edges)
    ndof = nv + ne

    rows, cols, vals = [], [], []
    Bs = np.zeros((len(tris), 3, 6))
    for e, tri in enumerate(tris):
        p = verts[tri]
        Ke, B, _ = _elem(p, E, nu, t)
        Bs[e] = B
        gid = [int(v) for v in tri]
        sgn = [1.0, 1.0, 1.0]
        for k in range(3):
            key, eid = elem_edges[e][k]
            a, b = key
            d = verts[b] - verts[a]
            gn = np.array([d[1], -d[0]]) / np.linalg.norm(d)   # global edge normal
            aL, bL = p[k], p[(k + 1) % 3]
            dL = bL - aL
            nl = np.array([dL[1], -dL[0]]) / np.linalg.norm(dL)
            sgn[k] = 1.0 if float(nl @ gn) > 0 else -1.0
            gid.append(nv + eid)
        s6 = np.array([1.0, 1.0, 1.0, sgn[0], sgn[1], sgn[2]])
        for i in range(6):
            for j in range(6):
                v = Ke[i, j] * s6[i] * s6[j]
                if v:
                    rows.append(gid[i]); cols.append(gid[j]); vals.append(v)
    K = sp.coo_matrix((vals, (rows, cols)), shape=(ndof, ndof)).tocsr()
    return K, nv, ndof, edges, Bs, elem_edges


def _edge_signs(verts, p, k, elem_edge):
    key, _ = elem_edge
    a, b = key
    d = verts[b] - verts[a]
    gn = np.array([d[1], -d[0]]) / np.linalg.norm(d)
    dL = p[(k + 1) % 3] - p[k]
    nl = np.array([dL[1], -dL[0]]) / np.linalg.norm(dL)
    return 1.0 if float(nl @ gn) > 0 else -1.0


# --------------------------------------------------------------------------- #
# solve
# --------------------------------------------------------------------------- #
def solve(part, t, E, nu, fixed_holes, load_pt, F, load_r,
          mesh_size=2.0, load_mode="rigid", tol=0.6):
    """Transverse bending of a Shapely polygon.

    fixed_holes : [(x, y, r)]   clamped bolt holes  (w = 0, dw/dn = 0)
    load_pt     : (x, y)        load point, usually the bore centre
    load_r      : bore radius (mesh nodes on that circle are the load rim)
    F           : total transverse force [N]
    load_mode   : "rigid"   rim rigidly tied to load_pt (pin / washer / hub)
                  "bearing" force spread on the rim half facing the load
    """
    verts, tris = _tri_mesh(part, size=mesh_size)
    K, nv, ndof, edges, Bs, elem_edges = assemble(verts, tris, t, E, nu)
    x, y = load_pt

    eqs = {}
    # clamped holes: w = 0 at rim nodes, dw/dn = 0 on rim edges
    for (hx, hy, hr) in fixed_holes:
        d = np.hypot(verts[:, 0] - hx, verts[:, 1] - hy)
        on = np.abs(d - hr) < tol
        for i in np.where(on)[0]:
            eqs[int(i)] = []
        for e, (a, b) in enumerate(edges):
            if on[a] and on[b]:
                m = 0.5 * (verts[a] + verts[b])
                if abs(math.hypot(m[0] - hx, m[1] - hy) - hr) < tol:
                    eqs[nv + e] = []

    # load rim
    dload = np.hypot(verts[:, 0] - x, verts[:, 1] - y)
    rim = np.abs(dload - load_r) < tol
    idx = np.where(rim)[0]

    if load_mode == "rigid":
        n_master = 3
        for i in idx:
            eqs[int(i)] = [(0, 1.0), (1, verts[i, 0] - x), (2, verts[i, 1] - y)]
    else:
        n_master = 0
        ang = np.arctan2(verts[idx, 1] - y, verts[idx, 0] - x)
        wgt = np.clip(-np.sin(ang), 0, None)          # peak at -y (hanging load)
        if wgt.sum() == 0:
            wgt = np.ones(len(idx))

    free = [d for d in range(ndof) if d not in eqs]
    nf = len(free)
    colf = {d: i for i, d in enumerate(free)}
    r_, c_, v_ = [], [], []
    for d in free:
        r_.append(d); c_.append(colf[d]); v_.append(1.0)
    for d, terms in eqs.items():
        for m, co in terms:
            r_.append(d); c_.append(nf + m); v_.append(co)
    T = sp.coo_matrix((v_, (r_, c_)), shape=(ndof, nf + n_master)).tocsr()

    Kr = (T.T @ K @ T).tocsc()
    fr = np.zeros(nf + n_master)
    if load_mode == "rigid":
        fr[nf] = -F
    else:
        fg = np.zeros(ndof)
        fg[idx] = -F * wgt / wgt.sum()
        fr = T.T @ fg
    q = splu(Kr).solve(fr)
    u = T @ q
    w = u[:nv]

    # element curvatures -> moments -> surface bending stress
    kappa = np.zeros((len(tris), 3))
    for e, tri in enumerate(tris):
        p = verts[tri]
        gid = [int(v) for v in tri]
        sgn = []
        for k in range(3):
            key, eid = elem_edges[e][k]
            sg = _edge_signs(verts, p, k, (key, eid))
            sgn.append(sg)
            gid.append(nv + eid)
        ul = np.array([u[g] for g in gid]) * np.array([1, 1, 1, sgn[0], sgn[1], sgn[2]])
        kappa[e] = Bs[e] @ ul
    C = E / (1 - nu ** 2) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])
    M = t ** 3 / 12.0 * (C @ kappa.T).T
    Mx, My, Mxy = M[:, 0], M[:, 1], M[:, 2]
    svm = 6.0 / t ** 2 * np.sqrt(Mx ** 2 - Mx * My + My ** 2 + 3 * Mxy ** 2)

    # equilibrium: sum of reactions on the clamped DOFs must equal F
    Ku = K @ u
    clamped = [d for d in eqs if d < nv]
    rsum = float(sum(Ku[d] for d in clamped))

    w_load = float(w[idx].mean()) if len(idx) else None
    return dict(verts=verts, tris=tris, w=w, u=u, M=M, svm=svm,
                tip=float(q[nf]) if load_mode == "rigid" else w_load,
                w_load=w_load, n_dof=ndof, n_elem=len(tris),
                F=F, t=t, idx_rim=idx, reaction=rsum)
