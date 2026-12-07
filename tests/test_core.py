"""Self-checks: analytic axial bar + DXF round-trip area."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import tempfile
import numpy as np
from shapely.geometry import box

from planesim import materials, mesh, solve, dxfio


def test_axial_bar():
    L, H, t = 200.0, 20.0, 4.0
    part = box(0, 0, L, H)
    V, T = mesh(part, H / 8.0)
    mat = materials.get_material("6061-T6")
    F = 2000.0
    r = solve(V, T, fixed_pts=[(0.0, H / 2)], fixed_r=H / 2 + 1.0,
              load_pt=(L, H / 2), load_dir=(1, 0), F=F,
              E=mat["E"], nu=mat["nu"], t=t, load_r=H / 2 + 1.0)
    xs = V[:, 0]
    mid = (xs > 0.3 * L) & (xs < 0.7 * L)
    vm_mid = float(np.median(r["vm"][mid]))
    expected = F / (t * H)
    assert abs(vm_mid - expected) / expected < 0.06, (vm_mid, expected)

    tip = xs > 0.95 * L
    ux = float(r["u"][tip, 0].mean())
    exp_disp = F * L / (mat["E"] * t * H)
    assert abs(ux - exp_disp) / exp_disp < 0.08, (ux, exp_disp)


def test_dxf_roundtrip():
    part = box(0, 0, 120, 50).difference(box(40, 15, 80, 35))
    d = tempfile.mkdtemp()
    p1 = os.path.join(d, "poly.dxf")
    dxfio.write_polyline_dxf(part, p1, smooth=False)
    m1 = dxfio.measure_dxf(p1, reference_area=part.area)
    assert abs(m1["removed"]) < 1.0, m1["removed"]

    p2 = os.path.join(d, "arc.dxf")
    dxfio.export_arc_dxf(part, p2, level="balanced")
    m2 = dxfio.measure_dxf(p2, reference_area=part.area)
    assert abs(m2["removed"]) < 3.0, m2["removed"]


if __name__ == "__main__":
    test_axial_bar()
    test_dxf_roundtrip()
    print("all tests passed")
