"""planesim — 2D plane-stress FEA + stress-guided topology optimization for sheet-metal / plate parts.

Units: mm, N, MPa, tonne (densities are given per mm^3).
"""
__version__ = "0.1.0"

from .materials import MATERIALS, get_material
from .geometry import read_dxf, auto_supports
from .mesh import mesh
from .fea import solve, make_field, run_case
from . import dxfio, topo, plotting, plate

__all__ = [
    "MATERIALS", "get_material",
    "read_dxf", "auto_supports",
    "mesh", "solve", "make_field", "run_case",
    "dxfio", "topo", "plotting", "plate",
]
