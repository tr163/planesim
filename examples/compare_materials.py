"""Example: compare materials on the same mesh (stress is E-independent).

usage:
    python examples/compare_materials.py --dxf part.dxf --thickness 4 --force 49.03
"""
import argparse
import numpy as np
from planesim import geometry, materials, fea, plotting


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dxf", required=True)
    ap.add_argument("--thickness", type=float, default=4.0)
    ap.add_argument("--force", type=float, default=49.03)
    ap.add_argument("--mesh", type=float, default=1.8)
    ap.add_argument("--materials", nargs="+", default=["5052-H32", "6061-T6", "7075-T6"])
    ap.add_argument("--out", default="materials_compare.png")
    args = ap.parse_args()

    part, circles, _ = geometry.read_dxf(args.dxf)
    sup = geometry.auto_supports(part, circles)
    V, T = None, None
    cases = {}
    for name in args.materials:
        mat = materials.get_material(name)
        case = fea.run_case(part, fixed_pts=sup["fixed_pts"], load_pt=sup["bore"][:2],
                            load_dir=(-1, 0), F=args.force, material=mat,
                            thickness=args.thickness, load_r=sup["bore"][2] + 15,
                            mesh_size=args.mesh)
        cases[name] = case
        s = plotting._summary(case, sup["bore"])
        print("%-10s body-max=%.2f MPa  max=%.3f mm  bore=%.3f mm  SF=%.1f"
              % (name, s["body_max"], s["umax"], s.get("bore_umag", float("nan")),
                 mat["sy"] / s["body_max"]))
    plotting.plot_comparison(cases, args.out, title="displacement comparison")
    print("saved", args.out)


if __name__ == "__main__":
    main()
