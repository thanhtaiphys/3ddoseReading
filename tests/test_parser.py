"""Unit tests for EGSnrc / DOSXYZnrc .3ddose parser and writer."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from egsnrc_3ddose.parser import DoseGrid3D, read_3ddose, write_3ddose


def test_roundtrip_multiline_and_nonuniform_grid(tmp_path: Path) -> None:
    x_edges = np.array([-2.0, -0.5, 0.0, 0.5, 2.0])  # non-uniform (1.5, 0.5, 0.5, 1.5 cm)
    y_edges = np.array([-1.0, 0.0, 1.0])
    z_edges = np.array([0.0, 0.2, 1.2, 3.2])

    rng = np.random.default_rng(7)
    dose = rng.uniform(1e-16, 1e-12, size=(3, 2, 4))
    err = rng.uniform(0.01, 0.15, size=(3, 2, 4))
    orig = DoseGrid3D(x_edges=x_edges, y_edges=y_edges, z_edges=z_edges, dose=dose, rel_error=err)

    fp = write_3ddose(orig, tmp_path / "wrapped_nonuniform.3ddose", precision=12, values_per_line=5)
    parsed = read_3ddose(fp)

    assert parsed.shape == (3, 2, 4)
    assert not parsed.is_uniform
    np.testing.assert_allclose(parsed.x_edges, x_edges, rtol=1e-11)
    np.testing.assert_allclose(parsed.y_edges, y_edges, rtol=1e-11)
    np.testing.assert_allclose(parsed.z_edges, z_edges, rtol=1e-11)
    np.testing.assert_allclose(parsed.dose, dose, rtol=1e-10)
    np.testing.assert_allclose(parsed.rel_error, err, rtol=1e-10)

    # Exact non-uniform total volume = 4.0 * 2.0 * 3.2 = 25.6 cm^3
    assert float(np.sum(parsed.voxel_volumes_cm3)) == pytest.approx(25.6, rel=1e-12)


def test_single_voxel_grid_center_index_safety(tmp_path: Path) -> None:
    """Fixes original IndexError when nx=ny=nz=1 (x_edges.size // 2 == 1 out of bounds)."""
    grid = DoseGrid3D(
        x_edges=np.array([0.0, 1.0]),
        y_edges=np.array([0.0, 1.0]),
        z_edges=np.array([0.0, 1.0]),
        dose=np.array([[[2.5]]]),
        rel_error=np.array([[[0.02]]]),
    )
    fp = write_3ddose(grid, tmp_path / "single.3ddose")
    parsed = read_3ddose(fp)
    assert parsed.center_indices == (0, 0, 0)
    assert parsed.is_uniform


def test_flip_y_option_and_malformed_file_rejection(tmp_path: Path) -> None:
    grid = DoseGrid3D(
        x_edges=np.array([0.0, 1.0]),
        y_edges=np.array([0.0, 1.0, 2.0]),
        z_edges=np.array([0.0, 1.0]),
        dose=np.array([[[1.0], [9.0]]]),
        rel_error=np.array([[[0.01], [0.05]]]),
    )
    fp = write_3ddose(grid, tmp_path / "flip.3ddose")
    native = read_3ddose(fp, flip_y=False)
    flipped = read_3ddose(fp, flip_y=True)
    assert native.dose[0, 0, 0] == pytest.approx(1.0)
    assert flipped.dose[0, 0, 0] == pytest.approx(9.0)

    bad = tmp_path / "non_monotonic.3ddose"
    bad.write_text("1 1 1\n1.0 0.0\n0.0 1.0\n0.0 1.0\n1.0\n0.01\n", encoding="utf-8")
    with pytest.raises(ValueError, match="strictly increasing"):
        read_3ddose(bad)

    trunc = tmp_path / "truncated.3ddose"
    trunc.write_text("2 2 2\n0 1 2\n0 1 2\n0 1 2\n1.0 2.0\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Truncated"):
        read_3ddose(trunc)
