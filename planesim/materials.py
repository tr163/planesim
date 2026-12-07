"""Material library. Units: E [MPa], rho [t/mm^3], sy [MPa]."""
import copy

MATERIALS = {
    "6061-T6":  dict(E=68900.0, nu=0.33, rho=2.70e-6, sy=276.0),
    "5052-H32": dict(E=70000.0, nu=0.33, rho=2.68e-6, sy=193.0),
    "5052-H34": dict(E=70000.0, nu=0.33, rho=2.68e-6, sy=215.0),
    "7075-T6":  dict(E=71700.0, nu=0.33, rho=2.81e-6, sy=503.0),
    "2024-T3":  dict(E=73100.0, nu=0.33, rho=2.78e-6, sy=345.0),
    "Q235":     dict(E=206000.0, nu=0.30, rho=7.85e-6, sy=235.0),
    "304":      dict(E=193000.0, nu=0.30, rho=7.90e-6, sy=205.0),
}


def get_material(name):
    """Return a copy of a material dict. Also accepts a dict directly."""
    if isinstance(name, dict):
        m = copy.deepcopy(name)
    else:
        key = name.strip()
        if key not in MATERIALS:
            raise KeyError("unknown material %r; available: %s" % (key, ", ".join(MATERIALS)))
        m = copy.deepcopy(MATERIALS[key])
    for k in ("E", "nu", "sy"):
        if k not in m:
            raise KeyError("material missing required key %r" % k)
    return m


def list_materials():
    for name, m in MATERIALS.items():
        print("%-10s E=%7.0f MPa  nu=%.2f  rho=%.2e t/mm3  sy=%5.0f MPa"
              % (name, m["E"], m["nu"], m["rho"], m["sy"]))
