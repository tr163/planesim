"""Triangular mesh generation using the `triangle` package."""
import numpy as np
import triangle as tr
from shapely.geometry import Polygon


def mesh(part, size=1.8):
    """Mesh a Shapely Polygon (with holes) and return (vertices, triangles)."""
    verts, segs, hpts = [], [], []

    def ring(co, hole):
        b = len(verts)
        pts = list(co)[:-1]
        for p in pts:
            verts.append((p[0], p[1]))
        n = len(pts)
        for i in range(n):
            segs.append((b + i, b + (i + 1) % n))
        if hole:
            rp = Polygon(co).representative_point()
            hpts.append((rp.x, rp.y))

    ring(part.exterior.coords, False)
    for r in part.interiors:
        ring(r.coords, True)

    A = dict(vertices=np.array(verts, float), segments=np.array(segs, np.int32))
    if hpts:
        A["holes"] = np.array(hpts, float)
    tt = tr.triangulate(A, f"pq26a{max(size*size, 0.5):.3f}")
    return tt["vertices"], tt["triangles"]
