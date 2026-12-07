"""Example: run plane-stress FEA on a DXF part.

usage:
    python examples/run_fea.py --dxf part.dxf --material 6061-T6 --thickness 4 --force 49.03
"""
import argparse
from planesim import geometry, materials, fea, plotting


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dxf", required=True)
    ap.add_argument("--material", default="6061-T6")
    ap.add_argument("--thickness", type=float, default=4.0)
    ap.add_argument("--force", type=float, default=49.03)
    ap.add_argument("--mesh", type=float, default=1.8)
    ap.add_argument("--out", default="fea_result")
    args = ap.parse_args()

    part, circles, _ = geometry.read_dxf(args.dxf)
    mat = materials.get_material(args.material)
    sup = geometry.auto_supports(part, circles)

    case = fea.run_case(part, fixed_pts=sup["fixed_pts"], load_pt=sup["bore"][:2],
                        load_dir=(-1, 0), F=args.force, material=mat,
                        thickness=args.thickness, load_r=sup["bore"][2] + 15,
                        mesh_size=args.mesh)
    s = plotting.plot_fea(case, args.out + ".png", label=args.material,
                          force=args.force, thickness=args.thickness, bore_xy=sup["bore"])
    print("body-max %.2f MPa | max disp %.3f mm | bore disp %.3f mm | SF %.1f"
          % (s["body_max"], s["umax"], s.get("bore_umag", float("nan")),
             mat["sy"] / s["body_max"]))


if __name__ == "__main__":
    main()
