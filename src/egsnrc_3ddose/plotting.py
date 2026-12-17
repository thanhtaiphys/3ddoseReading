"""Publication-grade 1D profile (with ±1σ MC uncertainty bands) and 2D orthogonal slice plots."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from egsnrc_3ddose.parser import DoseGrid3D
from egsnrc_3ddose.physics import AxisName, extract_profile, extract_slice


def _save_fig(fig: plt.Figure, output_path: str | Path, dpi: int = 300) -> Path:
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    suffix = out.suffix.lower()
    meta: dict[str, str] | None = None
    if suffix == ".png":
        meta = {"Author": "Thanh Tai Duong", "Software": "egsnrc-3ddose"}
    elif suffix == ".pdf":
        meta = {"Author": "Thanh Tai Duong", "Creator": "Thanh Tai Duong"}
    fig.savefig(out, dpi=dpi, bbox_inches="tight", metadata=meta)
    plt.close(fig)
    return out


def plot_central_profiles(
    grid: DoseGrid3D,
    values: np.ndarray,
    output_path: str | Path,
    *,
    sigma: np.ndarray | None = None,
    unit_label: str = "Energy Deposited (keV)",
    title: str = "EGSnrc .3ddose Central-Axis Profiles (with ±1σ MC Uncertainty)",
    dpi: int = 300,
) -> Path:
    """Plot 3-panel central-axis X, Y, and Z profiles in physical cm coordinates."""
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.6), sharey=False)
    axis_specs: list[tuple[AxisName, str, str]] = [
        ("x", "X Position (cm)", "#0072B2"),
        ("y", "Y Position (cm)", "#009E73"),
        ("z", "Z Depth / Position (cm)", "#D55E00"),
    ]

    for ax, (axis_key, xlabel, color) in zip(axes, axis_specs, strict=True):
        coords, prof, err = extract_profile(grid, values, axis_key, sigma=sigma)
        ax.plot(coords, prof, color=color, linewidth=1.8, label=f"{axis_key.upper()}-axis profile")
        if err is not None and np.any(err > 0):
            ax.fill_between(
                coords,
                prof - err,
                prof + err,
                color=color,
                alpha=0.22,
                label="±1σ MC uncertainty",
            )
        ax.set_xlabel(xlabel, fontsize=10.5, fontweight="semibold")
        ax.set_ylabel(unit_label, fontsize=10.0)
        ax.set_title(f"{axis_key.upper()}-Axis Profile", fontsize=11.5, fontweight="bold")
        ax.grid(True, linestyle="--", linewidth=0.5, alpha=0.55)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.legend(frameon=True, fontsize=8.5, loc="best")

    fig.suptitle(title, fontsize=13, fontweight="bold", y=1.02)
    fig.tight_layout()
    return _save_fig(fig, output_path, dpi=dpi)


def plot_orthogonal_slices(
    grid: DoseGrid3D,
    values: np.ndarray,
    output_path: str | Path,
    *,
    cbar_label: str = "Absorbed Dose (Gy/history)",
    title: str = "EGSnrc .3ddose Orthogonal Central Slices",
    cmap: str = "viridis",
    dpi: int = 300,
) -> Path:
    """Plot 3-panel Axial (XY), Coronal (XZ), and Sagittal (YZ) dose slices in cm."""
    fig, axes = plt.subplots(1, 3, figsize=(15.8, 5.0), layout="constrained")
    specs = [
        ("xy", "Axial (XY)"),
        ("xz", "Coronal (XZ)"),
        ("yz", "Sagittal (YZ)"),
    ]
    vmax = float(np.max(values)) if values.size else 1.0
    vmin = float(np.min(values)) if values.size else 0.0
    if vmax <= vmin:
        vmax = vmin + 1.0

    im = None
    for ax, (plane, label) in zip(axes, specs, strict=True):
        img, extent, (xlbl, ylbl), coord_cm = extract_slice(grid, values, plane)
        im = ax.imshow(
            img,
            origin="lower",
            extent=extent,
            aspect="auto",
            cmap=cmap,
            vmin=vmin,
            vmax=vmax,
        )
        slice_axis = {"xy": "z", "xz": "y", "yz": "x"}[plane]
        ax.set_title(f"{label} @ {slice_axis} = {coord_cm:.2f} cm", fontsize=11, fontweight="bold")
        ax.set_xlabel(xlbl, fontsize=10)
        ax.set_ylabel(ylbl, fontsize=10)

    if im is not None:
        cbar = fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.9, pad=0.02)
        cbar.set_label(cbar_label, fontsize=10.5, fontweight="semibold")

    fig.suptitle(title, fontsize=13, fontweight="bold", y=1.03)
    return _save_fig(fig, output_path, dpi=dpi)
