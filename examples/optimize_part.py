"""Example: stress-guided lightening, arc DXF export, re-verify.

usage:
    python examples/optimize_part.py --dxf part.dxf --material 6061-T6 --thickness 4 --target 0.20
"""
import argparse
from planesim import geometry, materials, fea, topo, dxfio, plotting


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dxf", required=True)
    ap.add_argument("--material", default="6061-T6")
    ap.add_argument("--thickness", type=float, default=4.0)
    ap.add_argument("--force", type=float, default=49.03)
    ap.add_argument("--target", type=float, default=0.20, help="fraction of material to remove")
    ap.add_argument("--mesh", type=float, default=1.8)
    ap.add_argument("--out", default="part_opt.dxf")
    ap.add_argument("--level", default="balanced", choices=["faithful", "balanced", "simple"])
    args = ap.parse_args()

    part, circles, _ = geometry.read_dxf(args.dxf)
    mat = materials.get_material(args.material)
    sup = geometry.auto_supports(part, circles)
    kw = dict(fixed_pts=sup["fixed_pts"], load_pt=sup["bore"][:2], load_dir=(-1, 0),
              F=args.force, material=mat, thickness=args.thickness,
              load_r=sup["bore"][2] + 15, mesh_size=args.mesh)

    base = fea.run_case(part, **kw)
    field = fea.make_field(base["res"])
    body_max = base["res"]["vm"][base["res"]["body"]].max()

    if len(part.interiors) >= 8:
        part2, n, grow, rem = topo.enlarge_low_stress_holes(part, field, args.target, body_max=body_max)
        print("enlarged %d low-stress holes by %.2f mm -> removed %.1f%%" % (n, grow, 100 * rem))
    else:
        part2, voids, rem = topo.stress_lighten(part, field, args.target)
        print("placed %d voids -> removed %.1f%%" % (len(voids), 100 * rem))

    info = dxfio.export_arc_dxf(part2, args.out, level=args.level)
    m = dxfio.measure_dxf(args.out, reference_area=part.area)
    print("DXF: %s  material=%.1f mm2  removed=%.2f%% (verified)" %
          (args.out, m["material_area"], m["removed"]))

    case2 = fea.run_case(part2, **kw)
    s = plotting.plot_fea(case2, args.out + "_FEA.png", label=args.material + " optimized",
                          force=args.force, thickness=args.thickness, bore_xy=sup["bore"])
    print("optimized: body-max %.2f MPa | max disp %.3f mm | SF %.1f"
          % (s["body_max"], s["umax"], mat["sy"] / s["body_max"]))


if __name__ == "__main__":
    main()
