"""egsnrc_3ddose: Verified Python parser, physics engine, and visualizer for EGSnrc .3ddose files.

Reference:
    Walters B, Kawrakow I, Rogers DWO. DOSXYZnrc Users Manual (NRCC Report PIRS-794revB).

Author: Thanh-Tai Duong, Ph.D. (https://thanhtaiduong.com/)
License: MIT
"""

from egsnrc_3ddose.parser import DoseGrid3D, read_3ddose, write_3ddose
from egsnrc_3ddose.physics import (
    CM3_TO_M3,
    ELEMENTARY_CHARGE_C,
    JOULE_TO_KEV,
    JOULE_TO_MEV,
    EnergyDepositionResult,
    calculate_energy_deposited,
    extract_profile,
    extract_slice,
)

__version__ = "2.0.0"

__all__ = [
    "__version__",
    "CM3_TO_M3",
    "ELEMENTARY_CHARGE_C",
    "JOULE_TO_KEV",
    "JOULE_TO_MEV",
    "DoseGrid3D",
    "EnergyDepositionResult",
    "read_3ddose",
    "write_3ddose",
    "calculate_energy_deposited",
    "extract_profile",
    "extract_slice",
]
