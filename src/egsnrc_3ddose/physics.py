"""CODATA 2022 SI energy deposition physics, uncertainty propagation, and slice/profile extraction.

Physical Constants (SI 2019 / CODATA 2022 exact definitions):
- Elementary charge: ``e = 1.602176634e-19 C`` (exact)
- Volume conversion: ``1 cm^3 = 1e-6 m^3`` (exact)
- Energy conversion: ``1 J = 1 / (e * 1e3) keV = 6.241509074460763e15 keV``
- Absorbed dose: ``1 Gy = 1 J / kg``

For any voxel ``i`` with volume ``V_i [cm^3]``, mass density ``rho [kg/m^3]``,
and absorbed dose ``D_i [Gy]``:
    ``m_i [kg] = rho [kg/m^3] * V_i [cm^3] * 1e-6``
    ``E_i [J]  = D_i [Gy] * m_i [kg]``
    ``sigma(E_i) [J] = |E_i| * rel_error_i``
    ``sigma(E_total) [J] = sqrt(sum_i sigma(E_i)^2)`` (independent voxel variance quadrature)
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np

from egsnrc_3ddose.parser import DoseGrid3D

ELEMENTARY_CHARGE_C: float = 1.602176634e-19
CM3_TO_M3: float = 1.0e-6
JOULE_TO_EV: float = 1.0 / ELEMENTARY_CHARGE_C
JOULE_TO_KEV: float = JOULE_TO_EV / 1.0e3
JOULE_TO_MEV: float = JOULE_TO_EV / 1.0e6

AxisName = Literal["x", "y", "z"]
PlaneName = Literal["xy", "xz", "yz"]


@dataclass(frozen=True)
class EnergyDepositionResult:
    """Voxel-level and total deposited energy with propagated statistical uncertainty."""

    voxel_mass_kg: np.ndarray
    energy_j: np.ndarray
    energy_kev: np.ndarray
    energy_mev: np.ndarray
    energy_sigma_j: np.ndarray
    energy_sigma_kev: np.ndarray
    total_energy_j: float
    total_energy_sigma_j: float
    total_energy_kev: float
    total_energy_sigma_kev: float
    total_energy_mev: float
    total_energy_sigma_mev: float
    total_relative_uncertainty: float


def calculate_energy_deposited(
    grid: DoseGrid3D,
    density_kg_m3: float | np.ndarray = 1000.0,
) -> EnergyDepositionResult:
    """Convert 3D absorbed dose (Gy) to voxel and total deposited energy (J, keV, MeV).

    Supports both uniform scalar density (e.g., ``1000.0 kg/m^3`` for water) and
    heterogeneous 3D density arrays matching ``grid.shape`` ``(nz, ny, nx)``, as well
    as non-uniform voxel grids via exact per-voxel volumes ``dx * dy * dz``.

    Args:
        grid: Parsed ``DoseGrid3D`` object with dose in Gy and edges in cm.
        density_kg_m3: Medium mass density in ``kg/m^3`` (scalar > 0 or 3D array >= 0).

    Returns:
        ``EnergyDepositionResult`` with energy maps, totals, and quadrature uncertainties.
    """
    rho = np.asarray(density_kg_m3, dtype=np.float64)
    if rho.ndim == 0:
        if float(rho) <= 0.0:
            raise ValueError("density_kg_m3 must be strictly positive")
    else:
        if rho.shape != grid.shape:
            raise ValueError(f"3D density array shape {rho.shape} != grid shape {grid.shape}")
        if np.any(rho < 0.0):
            raise ValueError("3D density array values must be non-negative")

    voxel_vol_m3 = grid.voxel_volumes_cm3 * CM3_TO_M3
    voxel_mass_kg = rho * voxel_vol_m3

    dose_f64 = grid.dose.astype(np.float64, copy=False)
    rel_err_f64 = np.abs(grid.rel_error.astype(np.float64, copy=False))

    energy_j = dose_f64 * voxel_mass_kg
    energy_kev = energy_j * JOULE_TO_KEV
    energy_mev = energy_j * JOULE_TO_MEV

    energy_sigma_j = np.abs(energy_j) * rel_err_f64
    energy_sigma_kev = energy_sigma_j * JOULE_TO_KEV

    total_j = float(np.sum(energy_j))
    total_sigma_j = float(np.sqrt(np.sum(energy_sigma_j**2)))
    total_kev = total_j * JOULE_TO_KEV
    total_sigma_kev = total_sigma_j * JOULE_TO_KEV
    total_mev = total_j * JOULE_TO_MEV
    total_sigma_mev = total_sigma_j * JOULE_TO_MEV
    rel_unc = (total_sigma_j / abs(total_j)) if total_j != 0.0 else 0.0

    return EnergyDepositionResult(
        voxel_mass_kg=voxel_mass_kg,
        energy_j=energy_j,
        energy_kev=energy_kev,
        energy_mev=energy_mev,
        energy_sigma_j=energy_sigma_j,
        energy_sigma_kev=energy_sigma_kev,
        total_energy_j=total_j,
        total_energy_sigma_j=total_sigma_j,
        total_energy_kev=total_kev,
        total_energy_sigma_kev=total_sigma_kev,
        total_energy_mev=total_mev,
        total_energy_sigma_mev=total_sigma_mev,
        total_relative_uncertainty=rel_unc,
    )


def extract_profile(
    grid: DoseGrid3D,
    values: np.ndarray,
    axis: AxisName,
    *,
    sigma: np.ndarray | None = None,
    ix: int | None = None,
    iy: int | None = None,
    iz: int | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    """Extract a 1D physical profile along ``x``, ``y``, or ``z`` (defaulting to grid center)."""
    cz, cy, cx = grid.center_indices
    x_i = cx if ix is None else ix
    y_i = cy if iy is None else iy
    z_i = cz if iz is None else iz

    if axis == "x":
        coords = grid.x_centers
        prof = values[z_i, y_i, :]
        err = sigma[z_i, y_i, :] if sigma is not None else None
    elif axis == "y":
        coords = grid.y_centers
        prof = values[z_i, :, x_i]
        err = sigma[z_i, :, x_i] if sigma is not None else None
    elif axis == "z":
        coords = grid.z_centers
        prof = values[:, y_i, x_i]
        err = sigma[:, y_i, x_i] if sigma is not None else None
    else:
        raise ValueError(f"Unsupported axis '{axis}'. Choose 'x', 'y', or 'z'.")

    return coords, prof, err


def extract_slice(
    grid: DoseGrid3D,
    values: np.ndarray,
    plane: PlaneName,
    index: int | None = None,
) -> tuple[np.ndarray, tuple[float, float, float, float], tuple[str, str], float]:
    """Extract a 2D orthogonal slice with physical extent ``(xmin, xmax, ymin, ymax)`` in cm."""
    cz, cy, cx = grid.center_indices
    if plane == "xy":
        idx = cz if index is None else index
        img = values[idx, :, :]
        extent = (
            float(grid.x_edges[0]),
            float(grid.x_edges[-1]),
            float(grid.y_edges[0]),
            float(grid.y_edges[-1]),
        )
        return img, extent, ("X (cm)", "Y (cm)"), float(grid.z_centers[idx])
    if plane == "xz":
        idx = cy if index is None else index
        img = values[:, idx, :]
        extent = (
            float(grid.x_edges[0]),
            float(grid.x_edges[-1]),
            float(grid.z_edges[0]),
            float(grid.z_edges[-1]),
        )
        return img, extent, ("X (cm)", "Z (cm)"), float(grid.y_centers[idx])
    if plane == "yz":
        idx = cx if index is None else index
        img = values[:, :, idx]
        extent = (
            float(grid.y_edges[0]),
            float(grid.y_edges[-1]),
            float(grid.z_edges[0]),
            float(grid.z_edges[-1]),
        )
        return img, extent, ("Y (cm)", "Z (cm)"), float(grid.x_centers[idx])
    raise ValueError(f"Unsupported plane '{plane}'. Choose 'xy', 'xz', or 'yz'.")
