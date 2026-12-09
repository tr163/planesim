"""Self-checks for the out-of-plane (plate bending) solver.

Both cases compare against closed-form Kirchhoff plate results:
  * cantilever strip, tip point load   ->  w = P L^3 / (3 E I)
  * simply supported square, uniform q ->  w = 0.00406 q a^4 / D   (nu = 0.3)
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from shapely.geometry import box

from planesim.mesh import mesh as tri_mesh
from planesim.plate import assemble


def _run(part, t, E, nu, eqs_fn, load_fn, size):
    V, T = tri_mesh(part, size=size)
    K, nv, ndof, edges, Bs, ee = assemble(V, T, t, E, nu)
    eqs = eqs_fn(V, nv, edges)
    free = [d for d in range(ndof) if d not in eqs]
    nf = len(free)
    col = {d: i for i, d in enumerate(free)}
    r, c, v = [], [], []
    for d in free:
        r.append(d); c.append(col[d]); v.append(1.0)
    for d, terms in eqs.items():
        for m, co in terms:
            r.append(d); c.append(nf + m); v.append(co)
    Tred = sp.coo_matrix((v, (r, c)), shape=(ndof, nf)).tocsr()
    fg = load_fn(V, ndof)
    q = splu((Tred.T @ K @ Tred).tocsc()).solve(Tred.T @ fg)
    return V, Tred @ q


def test_cantilever_strip():
    L, b, t, E, nu, P = 240.0, 20.0, 4.0, 70000.0, 0.33, 29.43
    part = box(0, 0, b, L)

    def eqs(V, nv, edges):
        d = {int(i): [] for i in np.where(np.abs(V[:, 1]) < 1e-6)[0]}
        d.update({nv + e: [] for e, (a, c) in enumerate(edges)
                  if abs(V[a, 1]) < 1e-6 and abs(V[c, 1]) < 1e-6})
        return d

    def load(V, ndof):
        f = np.zeros(ndof)
        f[int(np.argmin(np.hypot(V[:, 0] - b / 2, V[:, 1] - L)))] = -P
        return f

    V, u = _run(part, t, E, nu, eqs, load, size=2.0)
    tip = float(u[np.argmin(np.hypot(V[:, 0] - b / 2, V[:, 1] - L))])
    ana = -P * L ** 3 / (3 * E * b * t ** 3 / 12)
    assert abs(tip - ana) / abs(ana) < 0.03, (tip, ana)


def test_simply_supported_square():
    a, t, E, nu, q0 = 100.0, 2.0, 70000.0, 0.33, 0.002
    part = box(0, 0, a, a)

    def eqs(V, nv, edges):
        return {int(i): [] for i in np.where(
            (np.abs(V[:, 0]) < 1e-6) | (np.abs(V[:, 0] - a) < 1e-6) |
            (np.abs(V[:, 1]) < 1e-6) | (np.abs(V[:, 1] - a) < 1e-6))[0]}

    def load(V, ndof):
        f = np.zeros(ndof)
        f[:len(V)] = q0 * a * a / len(V)
        return f

    V, u = _run(part, t, E, nu, eqs, load, size=2.0)
    D = E * t ** 3 / (12 * (1 - nu ** 2))
    ana = 0.00406 * q0 * a ** 4 / D
    wmax = float(abs(u[:len(V)]).max())
    assert abs(wmax - ana) / ana < 0.06, (wmax, ana)
