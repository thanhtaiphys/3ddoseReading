"""CODATA 2022 dimensional verification, energy conservation, and uncertainty tests."""

from __future__ import annotations

import math

import numpy as np
import pytest

from egsnrc_3ddose.parser import DoseGrid3D
from egsnrc_3ddose.physics import (
    CM3_TO_M3,
    ELEMENTARY_CHARGE_C,
    JOULE_TO_KEV,
    JOULE_TO_MEV,
    calculate_energy_deposited,
    extract_profile,
    extract_slice,
)


def test_codata_2022_unit_cube_exact_physics() -> None:
    """1 cm^3 of water (1000 kg/m^3 -> 1e-3 kg) receiving 1 Gy MUST deposit exactly 1e-3 J."""
    grid = DoseGrid3D(
        x_edges=np.array([0.0, 1.0]),
        y_edges=np.array([0.0, 1.0]),
        z_edges=np.array([0.0, 1.0]),
        dose=np.array([[[1.0]]]),
        rel_error=np.array([[[0.05]]]),
    )
    res = calculate_energy_deposited(grid, density_kg_m3=1000.0)

    assert CM3_TO_M3 == 1.0e-6
    assert res.total_energy_j == pytest.approx(1.0e-3, rel=1e-15)
    assert res.total_energy_sigma_j == pytest.approx(5.0e-5, rel=1e-15)
    assert res.total_energy_kev == pytest.approx(1.0e-3 / (ELEMENTARY_CHARGE_C * 1e3), rel=1e-12)
    assert res.total_energy_mev == pytest.approx(res.total_energy_kev / 1000.0, rel=1e-15)
    assert res.total_relative_uncertainty == pytest.approx(0.05, rel=1e-15)


def test_lu177_notebook_double_1000x_cancellation_audit() -> None:
    """Prove why legacy notebook J was 1000x high while keV matched Lu-177 (~168.58 keV).

    Original notebook output:
        total_energy_J_legacy   = 2.7008653993854104e-11 J  (used 0.001 cm^3->m^3: 1000x high)
        total_energy_keV_legacy = 168.58801822963733 keV    (multiplied by 6.242e12: 1000x low)
    True SI energy in Joules is 2.7008653993854104e-14 J, which equals 168.575 keV in CODATA 2022.
    """
    true_j = 2.7008653993854104e-14
    grid = DoseGrid3D(
        x_edges=np.array([0.0, 1.0]),
        y_edges=np.array([0.0, 1.0]),
        z_edges=np.array([0.0, 1.0]),
        dose=np.array([[[true_j / 1.0e-3]]]),  # Gy in 1 g water voxel
        rel_error=np.array([[[0.01]]]),
    )
    res = calculate_energy_deposited(grid, density_kg_m3=1000.0)
    assert res.total_energy_j == pytest.approx(true_j, rel=1e-12)
    assert res.total_energy_kev == pytest.approx(168.574759, rel=1e-5)
    assert JOULE_TO_KEV == pytest.approx(6.241509074460763e15, rel=1e-12)
    assert JOULE_TO_MEV == pytest.approx(6.241509074460763e12, rel=1e-12)


def test_nonuniform_heterogeneous_density_and_quadrature_uncertainty() -> None:
    grid = DoseGrid3D(
        x_edges=np.array([0.0, 1.0, 3.0]),  # dx = [1.0, 2.0] cm
        y_edges=np.array([0.0, 1.0]),       # dy = [1.0] cm
        z_edges=np.array([0.0, 1.0]),       # dz = [1.0] cm
        dose=np.array([[[2.0, 1.0]]]),      # Gy
        rel_error=np.array([[[0.1, 0.2]]]),
    )
    rho = np.array([[[1000.0, 1500.0]]])    # water (1 g/cm^3) and cortical-like (1.5 g/cm^3)
    res = calculate_energy_deposited(grid, density_kg_m3=rho)

    # Voxel 0: vol=1 cm^3, m=1e-3 kg, D=2 Gy -> E0 = 2e-3 J, sigma0 = 2e-4 J
    # Voxel 1: vol=2 cm^3, m=3e-3 kg, D=1 Gy -> E1 = 3e-3 J, sigma1 = 6e-4 J
    assert res.total_energy_j == pytest.approx(5.0e-3, rel=1e-12)
    assert res.total_energy_sigma_j == pytest.approx(math.hypot(2.0e-4, 6.0e-4), rel=1e-12)

    # Profile and slice extraction
    cx, px, ex = extract_profile(grid, res.energy_j, "x", sigma=res.energy_sigma_j)
    np.testing.assert_allclose(cx, [0.5, 2.0])
    np.testing.assert_allclose(px, [2.0e-3, 3.0e-3])
    assert ex is not None and ex.shape == (2,)

    img, extent, labels, coord = extract_slice(grid, grid.dose, "xy")
    assert img.shape == (1, 2)
    assert extent == (0.0, 3.0, 0.0, 1.0)
    assert labels == ("X (cm)", "Y (cm)")
    assert coord == pytest.approx(0.5)
