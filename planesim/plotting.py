"""Matplotlib reporting: von Mises, principal-stress flow, displacement."""
import math
import numpy as np
from shapely.geometry import Polygon, Point

from .fea import make_field


def _summary(case, bore_xy=None):
    r = case["res"]
    V = case["V"]
    vm, umag, body = r["vm"], r["umag"], r["body"]
    vmb = float(vm[body].max())
    iu = int(np.argmax(umag))
    out = dict(body_max=vmb, raw_max=float(vm.max()),
               umax=float(umag[iu]), tip_xy=tuple(V[iu]))
    if bore_xy is not None:
        bore = np.array(bore_xy[:2])
        rr = bore_xy[2] if len(bore_xy) > 2 else 0.0
        s = np.where(np.linalg.norm(V - bore, axis=1) < rr + 8)[0]
        if len(s):
            Ub = r["u"][s].mean(axis=0)
            out["bore_xy"] = bore
            out["bore_u"] = Ub
            out["bore_umag"] = float(np.linalg.norm(Ub))
    return out


def plot_fea(case, out, label="", force=None, thickness=None, bore_xy=None, title=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False

    part = case["part"]
    V, T, r = case["V"], case["T"], case["res"]
    vm, umag = r["vm"], r["umag"]
    s = _summary(case, bore_xy)
    vmb = s["body_max"]

    field = make_field(r)
    GX, GY = np.meshgrid(field["gx"], field["gy"])
    mask = np.isfinite(field["VM"])
    pts = np.c_[GX.ravel(), GY.ravel()]
    inside = np.array([part.contains(Point(x, y)) for x, y in pts]).reshape(GX.shape)
    mask = mask & inside

    fig = plt.figure(figsize=(20, 11))
    ax1 = fig.add_subplot(1, 3, 1)
    tp = ax1.tripcolor(V[:, 0], V[:, 1], T, vm, shading="gouraud", cmap="turbo",
                       vmin=0, vmax=vmb * 1.05)
    ax1.set_aspect("equal")
    ax1.set_title("von Mises  body-max %.1f MPa" % vmb)
    fig.colorbar(tp, ax=ax1, shrink=0.6, label="MPa")

    ax2 = fig.add_subplot(1, 3, 2)
    ax2.tripcolor(V[:, 0], V[:, 1], T, vm, shading="gouraud", cmap="Greys",
                  vmin=0, vmax=vmb * 1.5, alpha=0.35)
    step = 4
    QGX, QGY = GX[::step, ::step], GY[::step, ::step]
    QTH = field["TH"][::step, ::step]
    QS1 = field["S1"][::step, ::step]
    QM = mask[::step, ::step]
    U = np.cos(QTH)
    Vv = np.sin(QTH)
    q = ax2.quiver(QGX[QM], QGY[QM], U[QM], Vv[QM], QS1[QM], cmap="jet",
                   scale=42, width=0.003, headwidth=3)
    ax2.set_aspect("equal")
    ax2.set_title("σ1 principal direction (stress flow)")
    fig.colorbar(q, ax=ax2, shrink=0.6, label="σ1 (MPa)")

    ax3 = fig.add_subplot(1, 3, 3)
    tp3 = ax3.tripcolor(V[:, 0], V[:, 1], T, umag, shading="gouraud", cmap="viridis")
    ax3.set_aspect("equal")
    ax3.set_title("displacement  max %.3f mm" % s["umax"])
    fig.colorbar(tp3, ax=ax3, shrink=0.6, label="mm")
    ax3.plot([s["tip_xy"][0]], [s["tip_xy"][1]], "r*", ms=14)

    if title is None:
        bits = [label]
        if force is not None:
            bits.append("%.1f N" % force)
        if thickness is not None:
            bits.append("t=%.1f mm" % thickness)
        title = " · ".join([b for b in bits if b])
    fig.suptitle(title, fontsize=15)
    fig.tight_layout()
    fig.savefig(out, dpi=120, bbox_inches="tight")
    plt.close(fig)
    s["figure"] = out
    return s


def plot_comparison(cases, out, title=None):
    """Overlay displacement fields for several materials sharing one mesh."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    n = len(cases)
    fig, axs = plt.subplots(1, n, figsize=(7 * n, 9))
    if n == 1:
        axs = [axs]
    for ax, (label, case) in zip(axs, cases.items()):
        V, T, r = case["V"], case["T"], case["res"]
        tp = ax.tripcolor(V[:, 0], V[:, 1], T, r["umag"], shading="gouraud", cmap="viridis")
        ax.set_aspect("equal")
        ax.set_title("%s  max %.3f mm" % (label, r["umag"].max()))
        fig.colorbar(tp, ax=ax, shrink=0.6, label="mm")
    if title:
        fig.suptitle(title, fontsize=15)
    fig.tight_layout()
    fig.savefig(out, dpi=120, bbox_inches="tight")
    plt.close(fig)
