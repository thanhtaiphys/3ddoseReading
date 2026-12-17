"""Standards-compliant ASCII parser and writer for EGSnrc / DOSXYZnrc .3ddose files.

Supports both single-line and arbitrarily wrapped multi-line ASCII .3ddose streams,
uniform and non-uniform rectilinear voxel grids, and full float64 precision.

Reference:
    Walters B, Kawrakow I, Rogers DWO. DOSXYZnrc Users Manual (NRCC Report PIRS-794revB).
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class DoseGrid3D:
    """Immutable 3D rectilinear dose and relative uncertainty grid from an EGSnrc .3ddose file.

    Array layout follows DOSXYZnrc Fortran-order rastering reshaped to ``(nz, ny, nx)``
    where axis 0 is Z, axis 1 is Y, and axis 2 is X (consistent with ``vmpri_lib``).
    Boundary coordinates ``x_edges``, ``y_edges``, ``z_edges`` are in centimeters (cm).
    """

    x_edges: np.ndarray
    y_edges: np.ndarray
    z_edges: np.ndarray
    dose: np.ndarray
    rel_error: np.ndarray

    @property
    def shape(self) -> tuple[int, int, int]:
        """Return ``(nz, ny, nx)`` voxel counts."""
        return (int(self.dose.shape[0]), int(self.dose.shape[1]), int(self.dose.shape[2]))

    @property
    def nx(self) -> int:
        return int(self.dose.shape[2])

    @property
    def ny(self) -> int:
        return int(self.dose.shape[1])

    @property
    def nz(self) -> int:
        return int(self.dose.shape[0])

    @property
    def dx(self) -> np.ndarray:
        """Voxel widths along X in cm (length ``nx``)."""
        return np.diff(self.x_edges)

    @property
    def dy(self) -> np.ndarray:
        """Voxel widths along Y in cm (length ``ny``)."""
        return np.diff(self.y_edges)

    @property
    def dz(self) -> np.ndarray:
        """Voxel widths along Z in cm (length ``nz``)."""
        return np.diff(self.z_edges)

    @property
    def x_centers(self) -> np.ndarray:
        """Voxel center coordinates along X in cm."""
        return 0.5 * (self.x_edges[:-1] + self.x_edges[1:])

    @property
    def y_centers(self) -> np.ndarray:
        """Voxel center coordinates along Y in cm."""
        return 0.5 * (self.y_edges[:-1] + self.y_edges[1:])

    @property
    def z_centers(self) -> np.ndarray:
        """Voxel center coordinates along Z in cm."""
        return 0.5 * (self.z_edges[:-1] + self.z_edges[1:])

    @property
    def voxel_volumes_cm3(self) -> np.ndarray:
        """Exact 3D array of voxel volumes in cm^3 with shape ``(nz, ny, nx)``."""
        return self.dz[:, None, None] * self.dy[None, :, None] * self.dx[None, None, :]

    @property
    def center_indices(self) -> tuple[int, int, int]:
        """Valid center voxel indices ``(iz, iy, ix)`` safely bounded for any grid size >= 1."""
        return (self.nz // 2, self.ny // 2, self.nx // 2)

    @property
    def is_uniform(self) -> bool:
        """Return True if voxel spacing is uniform along each axis."""
        return bool(
            np.allclose(self.dx, self.dx[0])
            and np.allclose(self.dy, self.dy[0])
            and np.allclose(self.dz, self.dz[0])
        )


def read_3ddose(
    file_path: str | Path,
    *,
    flip_y: bool = False,
    dtype: type[np.floating] = np.float64,
) -> DoseGrid3D:
    """Parse an ASCII EGSnrc / DOSXYZnrc ``.3ddose`` file cleanly into a ``DoseGrid3D``.

    Handles both single-line and multi-line wrapped coordinate, dose, and uncertainty blocks.

    Args:
        file_path: Path to the ``.3ddose`` file.
        flip_y: If True, reverses axis 1 (Y) to match legacy image-coordinate flip behavior.
            Defaults to False (native DOSXYZnrc physical coordinates, matching ``vmpri_lib``).
        dtype: Floating-point precision for dose and relative error arrays (default ``float64``).

    Returns:
        Validated ``DoseGrid3D`` instance.

    Raises:
        FileNotFoundError: If ``file_path`` does not exist.
        ValueError: If header dimensions, boundary monotonicity, or value counts are invalid.
    """
    path = Path(file_path)
    if not path.is_file():
        raise FileNotFoundError(f".3ddose file not found: {path}")

    raw_text = path.read_text(encoding="utf-8", errors="strict")
    tokens = np.asarray(raw_text.split(), dtype=np.float64)
    if tokens.size < 3:
        raise ValueError("Invalid .3ddose file: missing (nx, ny, nz) header")

    nx, ny, nz = int(tokens[0]), int(tokens[1]), int(tokens[2])
    if nx <= 0 or ny <= 0 or nz <= 0:
        raise ValueError(f"Voxel counts must be positive integers, got ({nx}, {ny}, {nz})")
    if not (tokens[0] == nx and tokens[1] == ny and tokens[2] == nz):
        raise ValueError("First three .3ddose header values must be integers (nx, ny, nz)")

    n_vox = nx * ny * nz
    n_edges = (nx + 1) + (ny + 1) + (nz + 1)
    expected_min = 3 + n_edges + n_vox

    if tokens.size < expected_min:
        raise ValueError(
            f"Truncated .3ddose file: expected at least {expected_min} numbers, got {tokens.size}"
        )

    cursor = 3
    x_edges = tokens[cursor : cursor + nx + 1].copy()
    cursor += nx + 1
    y_edges = tokens[cursor : cursor + ny + 1].copy()
    cursor += ny + 1
    z_edges = tokens[cursor : cursor + nz + 1].copy()
    cursor += nz + 1

    for axis_name, edges in (("x", x_edges), ("y", y_edges), ("z", z_edges)):
        if not np.all(np.isfinite(edges)) or not np.all(np.diff(edges) > 0.0):
            raise ValueError(f"Voxel boundaries along {axis_name} must be finite and strictly increasing")

    dose = tokens[cursor : cursor + n_vox].astype(dtype, copy=True).reshape((nz, ny, nx))
    cursor += n_vox

    remaining = tokens.size - cursor
    if remaining >= n_vox:
        rel_error = tokens[cursor : cursor + n_vox].astype(dtype, copy=True).reshape((nz, ny, nx))
    elif remaining == 0:
        rel_error = np.zeros((nz, ny, nx), dtype=dtype)
    else:
        raise ValueError(
            f"Partially truncated uncertainty block: expected 0 or {n_vox} values, got {remaining}"
        )

    if flip_y:
        dose = np.flip(dose, axis=1).copy()
        rel_error = np.flip(rel_error, axis=1).copy()

    return DoseGrid3D(
        x_edges=x_edges,
        y_edges=y_edges,
        z_edges=z_edges,
        dose=dose,
        rel_error=rel_error,
    )


def write_3ddose(
    grid: DoseGrid3D,
    file_path: str | Path,
    *,
    precision: int = 8,
    values_per_line: int | None = None,
) -> Path:
    """Write a ``DoseGrid3D`` to standard ASCII DOSXYZnrc ``.3ddose`` format."""
    out = Path(file_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    fmt = f"{{:.{precision}g}}"

    def _format_block(arr: np.ndarray) -> str:
        flat = arr.ravel()
        if values_per_line is None or values_per_line <= 0:
            return " ".join(fmt.format(float(v)) for v in flat)
        lines = []
        for start in range(0, flat.size, values_per_line):
            chunk = flat[start : start + values_per_line]
            lines.append(" ".join(fmt.format(float(v)) for v in chunk))
        return "\n".join(lines)

    def _format_single_line(arr: np.ndarray) -> str:
        return " ".join(fmt.format(float(v)) for v in arr.ravel())

    content = "\n".join(
        [
            f"  {grid.nx}  {grid.ny}  {grid.nz}",
            _format_single_line(grid.x_edges),
            _format_single_line(grid.y_edges),
            _format_single_line(grid.z_edges),
            _format_block(grid.dose),
            _format_block(grid.rel_error),
        ]
    )
    out.write_text(content + "\n", encoding="utf-8")
    return out
