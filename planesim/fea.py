"""2D plane-stress linear-elastic FEA + nodal field interpolation."""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree
from scipy.interpolate import griddata

from .mesh import mesh as _mesh


def solve(V, T, fixed_pts, fixed_r, load_pt, load_dir, F, E, nu, t, load_r=4.0):
    """Plane-stress CST (constant strain triangle) solve.

    Units: mm, N, MPa.  Returns dict with vm, s1, s2, theta, u, umag, body, V, T.
    """
    x, y = V[:, 0], V[:, 1]
    i, j, k = T[:, 0], T[:, 1], T[:, 2]
    det = (x[j]-x[i])*(y[k]-y[i]) - (x[k]-x[i])*(y[j]-y[i])
    T[det < 0] = T[det < 0][:, [0, 2, 1]]
    i, j, k = T[:, 0], T[:, 1], T[:, 2]
    det = (x[j]-x[i])*(y[k]-y[i]) - (x[k]-x[i])*(y[j]-y[i])
    A = 0.5 * det
    b1, b2, b3 = y[j]-y[k], y[k]-y[i], y[i]-y[j]
    c1, c2, c3 = x[k]-x[j], x[i]-x[k], x[j]-x[i]
    B = np.zeros((len(T), 3, 6))
    B[:, 0, 0], B[:, 0, 2], B[:, 0, 4] = b1, b2, b3
    B[:, 1, 1], B[:, 1, 3], B[:, 1, 5] = c1, c2, c3
    B[:, 2, 0], B[:, 2, 2], B[:, 2, 4] = c1, c2, c3
    B[:, 2, 1], B[:, 2, 3], B[:, 2, 5] = b1, b2, b3
    B /= (2 * A)[:, None, None]
    D = np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1-nu)/2]]) * E / (1 - nu**2)
    Ke = t * A[:, None, None] * np.einsum('nki,kl,nlj->nij', B, D, B)
    nn = len(V)
    ndof = 2 * nn
    ld = np.empty((len(T), 6), np.int64)
    ld[:, 0], ld[:, 1] = 2*i, 2*i+1
    ld[:, 2], ld[:, 3] = 2*j, 2*j+1
    ld[:, 4], ld[:, 5] = 2*k, 2*k+1
    rows = np.broadcast_to(ld[:, :, None], (len(T), 6, 6)).ravel()
    cols = np.broadcast_to(ld[:, None, :], (len(T), 6, 6)).ravel()
    K = sp.coo_matrix((Ke.ravel(), (rows, cols)), shape=(ndof, ndof)).tocsr()

    f = np.zeros(ndof)
    fixed = np.zeros(ndof, bool)
    for p in fixed_pts:
        s = np.where(np.linalg.norm(V - np.array(p), axis=1) < fixed_r)[0]
        fixed[2*s] = True
        fixed[2*s+1] = True
    if fixed.sum() == 0:
        raise ValueError("固定区域没有选到节点（固定半径太小或固定点不在零件上）")

    d = np.array(load_dir, float)
    d /= np.linalg.norm(d)
    s = np.where(np.linalg.norm(V - np.array(load_pt), axis=1) < load_r)[0]
    if len(s) == 0:
        s = np.array([int(np.argmin(np.linalg.norm(V - np.array(load_pt), axis=1)))])
    for dof in (0, 1):
        f[2*s+dof] += F * d[dof] / len(s)

    free = ~fixed
    u = np.zeros(ndof)
    u[free] = spsolve(K[free][:, free], f[free])
    U = u.reshape(-1, 2)
    umag = np.linalg.norm(U, axis=1)
    ue = u[ld]
    sig = np.einsum('kl,nlj,nj->nk', D, B, ue)
    sxx = np.zeros(nn); syy = np.zeros(nn); txy = np.zeros(nn); ws = np.zeros(nn)
    for n in range(3):
        np.add.at(sxx, T[:, n], sig[:, 0] * A)
        np.add.at(syy, T[:, n], sig[:, 1] * A)
        np.add.at(txy, T[:, n], sig[:, 2] * A)
        np.add.at(ws, T[:, n], A)
    sxx /= ws; syy /= ws; txy /= ws
    vm = np.sqrt(sxx**2 - sxx*syy + syy**2 + 3*txy**2)
    s1 = (sxx + syy)/2 + np.sqrt(((sxx-syy)/2)**2 + txy**2)
    s2 = (sxx + syy)/2 - np.sqrt(((sxx-syy)/2)**2 + txy**2)
    th = 0.5 * np.arctan2(2*txy, sxx - syy)
    e = np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
    e = np.sort(e, axis=1)
    uu, cc = np.unique(e, axis=0, return_counts=True)
    nb = np.unique(uu[cc == 1])
    dist, _ = cKDTree(V[nb]).query(V)
    body = dist > 1.5
    return dict(vm=vm, s1=s1, s2=s2, theta=th, u=U, umag=umag, body=body, V=V, T=T)


def make_field(res):
    """Interpolate nodal results onto a regular grid for plotting/optimization."""
    V = res["V"]
    x0, y0, x1, y1 = V[:, 0].min(), V[:, 1].min(), V[:, 0].max(), V[:, 1].max()
    step = max((x1-x0)/220, (y1-y0)/220, 0.8)
    gx = np.arange(x0, x1+step, step)
    gy = np.arange(y0, y1+step, step)
    GX, GY = np.meshgrid(gx, gy)
    pts = np.c_[GX.ravel(), GY.ravel()]

    def interp(v):
        a = griddata(V, v, pts, method="linear")
        m = np.isnan(a)
        if m.any():
            a[m] = griddata(V, v, pts[m], method="nearest")
        return a.reshape(GX.shape)

    return dict(gx=gx, gy=gy, VM=interp(res["vm"]), S1=interp(res["s1"]),
                S2=interp(res["s2"]), TH=interp(res["theta"]))


def run_case(part, fixed_pts, load_pt, load_dir, F, material, thickness,
             fixed_r=6.0, load_r=None, mesh_size=1.8, fallbacks=(1.8, 2.0, 2.3, 2.6, 3.0)):
    """Mesh + solve with automatic mesh-size fallback.

    Returns dict(part, material, thickness, V, T, res, mesh_size).
    """
    sizes = []
    for s in (mesh_size,) + tuple(fallbacks):
        if s not in sizes:
            sizes.append(s)
    bore_r = 0.0
    if load_r is None:
        load_r = 8.0
    last = None
    for s in sizes:
        try:
            V, T = _mesh(part, s)
            r = solve(V, T, fixed_pts=fixed_pts, fixed_r=fixed_r,
                      load_pt=load_pt, load_dir=load_dir, F=F,
                      E=material["E"], nu=material["nu"], t=thickness, load_r=load_r)
            vmb = r["vm"][r["body"]].max()
            if np.isfinite(vmb) and np.isfinite(r["umag"]).all():
                return dict(part=part, material=material, thickness=thickness,
                            V=V, T=T, res=r, mesh_size=s)
            last = "non-finite result at mesh %.1f" % s
        except Exception as ex:
            last = str(ex)
    raise RuntimeError("FEA failed on all mesh sizes: %s" % last)
