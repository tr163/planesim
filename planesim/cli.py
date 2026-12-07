"""Command line interface: python -m planesim <command> ...

Commands
--------
materials   list the material library
fea         run a plane-stress FEA on a DXF part and save plots
optimize    stress-guided lightening (+ optional sigma1 bridges) then re-verify
arcify      convert a DXF to clean true-arc closed contours
verify      re-read a DXF and report material area / removal
"""
import argparse
import os
import sys
import math

from . import materials as matlib
from . import geometry as geom
from . import fea as feamod
from . import topo
from . import dxfio
from . import plotting
from .materials import get_material


def _xy(s):
    a = s.replace(" ", "").split(",")
    if len(a) != 2:
        raise argparse.ArgumentTypeError("expected 'x,y'")
    return (float(a[0]), float(a[1]))


def _prefix(path, suffix):
    stem = os.path.splitext(os.path.basename(path))[0]
    return os.path.join(os.path.dirname(path) or ".", stem + suffix)


def _supports(args, part, circles):
    bore = None
    if args.fixed_xy:
        fixed = [tuple(p) for p in args.fixed_xy]
        if args.load_xy is None:
            raise SystemExit("--load-xy is required when --fixed-xy is given")
        load_xy = tuple(args.load_xy)
    else:
        sup = geom.auto_supports(part, circles)
        bore = sup["bore"]
        fixed = sup["fixed_pts"]
        load_xy = tuple(bore[:2])
    if args.load_xy is not None:
        load_xy = tuple(args.load_xy)
    load_r = args.load_r
    if load_r is None:
        load_r = (bore[2] + 15) if bore is not None else 8.0
    bore_info = (load_xy[0], load_xy[1], (bore[2] if bore is not None else 0.0))
    return fixed, load_xy, load_r, bore_info


def cmd_materials(args):
    matlib.list_materials()


def cmd_fea(args):
    part, circles, _ = geom.read_dxf(args.dxf)
    mat = get_material(args.material)
    t = args.thickness
    F = args.force
    dirv = args.load_dir
    fixed, load_xy, load_r, bore_info = _supports(args, part, circles)

    case = feamod.run_case(part, fixed_pts=fixed, load_pt=load_xy, load_dir=dirv,
                           F=F, material=mat, thickness=t, fixed_r=args.fixed_r,
                           load_r=load_r, mesh_size=args.mesh)
    out = args.out or _prefix(args.dxf, "_FEA")
    s = plotting.plot_fea(case, out + ".png", label="%s  %s" % (matlib_name(args.material), args.dxf),
                          force=F, thickness=t, bore_xy=bore_info)
    _print_summary("FEA", part, mat, t, F, s, case["mesh_size"])

    txt = out + ".txt"
    with open(txt, "w", encoding="utf-8") as fh:
        fh.write("dxf=%s\nmaterial=%s t=%.2f force=%.2f dir=%s mesh=%.2f\n"
                 % (args.dxf, args.material, t, F, dirv, case["mesh_size"]))
        fh.write("part_area=%.2f holes=%d\n" % (part.area, len(part.interiors)))
        fh.write("body_max_vm=%.3f MPa\nraw_max_vm=%.3f MPa\n"
                 % (s["body_max"], s["raw_max"]))
        fh.write("max_disp=%.4f mm on (%.2f,%.2f)\n" % (s["umax"], *s["tip_xy"]))
        if "bore_umag" in s:
            fh.write("bore_disp=%.4f mm vector=(%.4f,%.4f)\n"
                     % (s["bore_umag"], s["bore_u"][0], s["bore_u"][1]))
        fh.write("safety_factor=%.2f\n" % (mat["sy"] / s["body_max"]))
    print("saved: %s.png / %s" % (out, txt))


def cmd_optimize(args):
    part, circles, _ = geom.read_dxf(args.dxf)
    mat = get_material(args.material)
    t, F, dirv = args.thickness, args.force, args.load_dir
    fixed, load_xy, load_r, bore_info = _supports(args, part, circles)

    base = feamod.run_case(part, fixed_pts=fixed, load_pt=load_xy, load_dir=dirv,
                           F=F, material=mat, thickness=t, fixed_r=args.fixed_r,
                           load_r=load_r, mesh_size=args.mesh)
    s0 = plotting._summary(base, bore_info)
    field = feamod.make_field(base["res"])

    print("baseline: area=%.1f body-max=%.2f MPa SF=%.1f"
          % (part.area, s0["body_max"], mat["sy"] / s0["body_max"]))

    if len(part.interiors) >= 8:
        part2, n_elig, grow, rem = topo.enlarge_low_stress_holes(
            part, field, args.target_removed, body_max=s0["body_max"], skin=args.skin)
        print("enlarge low-stress holes: eligible=%d grow=%.2fmm -> removed %.1f%%"
              % (n_elig, grow, 100 * rem))
    else:
        part2, voids, rem = topo.stress_lighten(
            part, field, args.target_removed, margin=args.margin,
            void_L=args.void_l, void_W=args.void_w, clear=args.clear,
            mat_area=part.area)
        print("stress_lighten: voids=%d target=%.0f%% -> removed %.1f%%"
              % (len(voids), 100 * args.target_removed, 100 * rem))

    if args.bridges > 0:
        skip = [tuple(bore_info[:2])] + [tuple(p) for p in fixed]
        part2, ribs = topo.add_principal_bridges(
            part2, field, n_voids=args.bridges, width=args.bridge_width,
            curved=not args.straight_bridges, skip_centers=skip,
            skip_r=args.skip_r)
        print("bridges: added %d sigma1 ribs (width %.1f)" % (len(ribs), args.bridge_width))

    out = args.out or _prefix(args.dxf, "_opt")
    if args.arc:
        info = dxfio.export_arc_dxf(part2, out, level=args.level)
        print("export arc DXF: %s  material=%.1f  circles=%d"
              % (out, info["material_area"], info["n_circles"]))
    else:
        dxfio.write_polyline_dxf(part2, out, smooth=True)
        print("export polyline DXF: %s" % out)

    # re-run FEA on the optimized geometry
    case2 = feamod.run_case(part2, fixed_pts=fixed, load_pt=load_xy, load_dir=dirv,
                            F=F, material=mat, thickness=t, fixed_r=args.fixed_r,
                            load_r=load_r, mesh_size=args.mesh)
    s1 = plotting.plot_fea(case2, out + "_FEA.png",
                           label="optimized %s" % matlib_name(args.material),
                           force=F, thickness=t, bore_xy=bore_info)
    removed_total = 100 * (1 - part2.area / part.area)
    _print_summary("optimized", part2, mat, t, F, s1, case2["mesh_size"], removed_total)


def cmd_arcify(args):
    try:
        part, circles, _ = geom.read_dxf(args.dxf)
    except Exception:
        part, circles = dxfio.flatten_part(args.dxf)
    info = dxfio.export_arc_dxf(part, args.out, level=args.level)
    ref = args.ref_area or part.area
    m = dxfio.measure_dxf(args.out, reference_area=ref)
    print("arcify: %s -> %s" % (args.dxf, args.out))
    print("  voids=%d circles=%d  exterior=%.1f  material=%.1f  removed=%.2f%% (ref %.1f)"
          % (info["n_voids"], info["n_circles"], m["exterior_area"],
             m["material_area"], m.get("removed", float("nan")), ref))


def cmd_verify(args):
    m = dxfio.measure_dxf(args.dxf, reference_area=args.ref_area)
    print("verify: %s" % args.dxf)
    print("  holes=%d exterior=%.2f material=%.2f"
          % (m["n_holes"], m["exterior_area"], m["material_area"]))
    if args.ref_area:
        print("  removed=%.2f%% (ref %.2f)" % (m["removed"], args.ref_area))


def matlib_name(name):
    return name


def _print_summary(tag, part, mat, t, F, s, mesh_size, removed=None):
    print("\n[%s]" % tag)
    print("  part area=%.1f mm2  holes=%d  mesh=%.2f" % (part.area, len(part.interiors), mesh_size))
    print("  material E=%.0f MPa  t=%.2f mm  F=%.2f N" % (mat["E"], t, F))
    print("  body-max von Mises = %.2f MPa" % s["body_max"])
    print("  raw max von Mises   = %.2f MPa (boundary singularity)" % s["raw_max"])
    print("  max displacement    = %.3f mm at (%.1f, %.1f)" % (s["umax"], *s["tip_xy"]))
    if "bore_umag" in s:
        print("  bore-end displacement= %.3f mm  vector=(%.3f, %.3f)"
              % (s["bore_umag"], s["bore_u"][0], s["bore_u"][1]))
    print("  safety factor (Sy/body-max) = %.1f" % (mat["sy"] / s["body_max"]))
    if removed is not None:
        print("  material removed vs original = %.1f%%" % removed)


def build_parser():
    p = argparse.ArgumentParser(prog="planesim",
                                description="2D plane-stress FEA + stress-guided topology optimization")
    sub = p.add_subparsers(dest="cmd", required=True)

    m = sub.add_parser("materials", help="list material library")
    m.set_defaults(func=cmd_materials)

    common = dict()
    def add_sim_args(q):
        q.add_argument("--dxf", required=True)
        q.add_argument("--material", default="6061-T6")
        q.add_argument("--thickness", type=float, default=4.0)
        q.add_argument("--force", type=float, default=49.03, help="total load [N]")
        q.add_argument("--load-dir", type=lambda s: tuple(float(x) for x in s.split(",")),
                       default=(-1.0, 0.0))
        q.add_argument("--load-xy", type=_xy, default=None)
        q.add_argument("--fixed-xy", type=_xy, action="append", default=None)
        q.add_argument("--fixed-r", type=float, default=6.0)
        q.add_argument("--load-r", type=float, default=None)
        q.add_argument("--mesh", type=float, default=1.8)
        q.add_argument("--out", default=None)

    q = sub.add_parser("fea", help="run plane-stress FEA and save plots")
    add_sim_args(q)
    q.set_defaults(func=cmd_fea)

    q = sub.add_parser("optimize", help="stress-guided lightening + re-verify")
    add_sim_args(q)
    q.add_argument("--target-removed", type=float, default=0.35)
    q.add_argument("--margin", type=float, default=5.0)
    q.add_argument("--void-l", type=float, default=20.0)
    q.add_argument("--void-w", type=float, default=7.0)
    q.add_argument("--clear", type=float, default=4.0)
    q.add_argument("--skin", type=float, default=3.0)
    q.add_argument("--bridges", type=int, default=0)
    q.add_argument("--bridge-width", type=float, default=2.0)
    q.add_argument("--straight-bridges", action="store_true")
    q.add_argument("--skip-r", type=float, default=0.0)
    q.add_argument("--arc", action="store_true")
    q.add_argument("--level", default="balanced", choices=["faithful", "balanced", "simple"])
    q.set_defaults(func=cmd_optimize)

    q = sub.add_parser("arcify", help="clean true-arc DXF export")
    q.add_argument("--dxf", required=True)
    q.add_argument("--out", required=True)
    q.add_argument("--level", default="balanced", choices=["faithful", "balanced", "simple"])
    q.add_argument("--ref-area", type=float, default=None)
    q.set_defaults(func=cmd_arcify)

    q = sub.add_parser("verify", help="re-read DXF and report area/removal")
    q.add_argument("--dxf", required=True)
    q.add_argument("--ref-area", type=float, default=None)
    q.set_defaults(func=cmd_verify)
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
