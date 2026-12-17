"""Command-line interface (`egsnrc-3ddose`) for inspecting, analyzing, and plotting .3ddose files."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from egsnrc_3ddose.parser import DoseGrid3D, read_3ddose, write_3ddose
from egsnrc_3ddose.physics import calculate_energy_deposited
from egsnrc_3ddose.plotting import plot_central_profiles, plot_orthogonal_slices


def generate_synthetic_dpk_3ddose(output_file: Path, n: int = 21, seed: int = 2026) -> DoseGrid3D:
    """Create a synthetic water-phantom isotropic point-source .3ddose file (Lu-177 scale)."""
    rng = np.random.default_rng(seed)
    edges = np.linspace(-1.05, 1.05, n + 1)  # 0.1 cm voxels in water
    centers = 0.5 * (edges[:-1] + edges[1:])
    zz, yy, xx = np.meshgrid(centers, centers, centers, indexing="ij")
    r = np.sqrt(xx**2 + yy**2 + zz**2) + 0.05  # cm, avoid r=0 singularity

    # Synthetic exponentially attenuated 1/r^2 beta dose-point-kernel profile scaled to ~147 keV
    raw_kernel = np.exp(-r / 0.12) / (r**2)
    # Normalize so total energy deposited in water (1000 kg/m^3) is ~147.0 keV
    voxel_vol_m3 = (0.1**3) * 1.0e-6
    voxel_mass_kg = 1000.0 * voxel_vol_m3
    target_j = 147.0 / (1.0 / 1.602176634e-19 / 1.0e3)
    dose_gy = raw_kernel * (target_j / (np.sum(raw_kernel) * voxel_mass_kg))
    rel_err = np.clip(0.015 + 0.06 * (r / float(np.max(r))) + rng.uniform(0, 0.005, size=r.shape), 0.005, 0.25)

    grid = DoseGrid3D(x_edges=edges, y_edges=edges, z_edges=edges, dose=dose_gy, rel_error=rel_err)
    write_3ddose(grid, output_file, values_per_line=8)
    return grid


def run_demo(output_dir: Path) -> dict[str, str]:
    """Generate a synthetic .3ddose file, parse it, compute CODATA energy, and save figures."""
    output_dir.mkdir(parents=True, exist_ok=True)
    demo_file = output_dir / "synthetic_water_dpk.3ddose"
    generate_synthetic_dpk_3ddose(demo_file)

    grid = read_3ddose(demo_file)
    res = calculate_energy_deposited(grid, density_kg_m3=1000.0)

    prof_png = plot_central_profiles(
        grid,
        res.energy_kev,
        output_dir / "synthetic_dpk_profiles_kev.png",
        sigma=res.energy_sigma_kev,
        unit_label="Energy Deposited per Voxel (keV)",
        title="Synthetic Water DPK (.3ddose): Central-Axis Profiles (±1σ Uncertainty)",
    )
    slice_png = plot_orthogonal_slices(
        grid,
        res.energy_kev,
        output_dir / "synthetic_dpk_orthogonal_slices.png",
        cbar_label="Energy Deposited per Voxel (keV)",
        title="Synthetic Water DPK (.3ddose): Orthogonal Central Slices",
    )

    summary = {
        "input_file": str(demo_file),
        "shape_nz_ny_nx": list(grid.shape),
        "is_uniform_grid": grid.is_uniform,
        "total_energy_j": res.total_energy_j,
        "total_energy_sigma_j": res.total_energy_sigma_j,
        "total_energy_kev": round(res.total_energy_kev, 4),
        "total_energy_sigma_kev": round(res.total_energy_sigma_kev, 4),
        "total_relative_uncertainty_pct": round(res.total_relative_uncertainty * 100.0, 4),
        "profiles_plot": str(prof_png),
        "slices_plot": str(slice_png),
    }
    summary_json = output_dir / "synthetic_dpk_summary.json"
    summary_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return {k: str(v) for k, v in summary.items()}


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="egsnrc-3ddose",
        description="Verified EGSnrc/DOSXYZnrc .3ddose parser, CODATA energy calculator & plotter.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_ana = sub.add_parser("analyze", help="Parse a .3ddose file, compute energy & render plots.")
    p_ana.add_argument("input_file", type=Path, help="Path to .3ddose file.")
    p_ana.add_argument("--density", type=float, default=1000.0, help="Medium density in kg/m^3 (default: 1000.0 water).")
    p_ana.add_argument("--flip-y", action="store_true", help="Reverse Y axis for legacy orientation parity.")
    p_ana.add_argument("--output-dir", type=Path, default=Path("outputs"))

    p_demo = sub.add_parser("demo", help="Run a self-contained synthetic water DPK .3ddose demo.")
    p_demo.add_argument("--output-dir", type=Path, default=Path("outputs/demo_3ddose"))

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "demo":
        info = run_demo(args.output_dir)
        print(json.dumps(info, indent=2))
        return 0

    if args.command == "analyze":
        grid = read_3ddose(args.input_file, flip_y=args.flip_y)
        res = calculate_energy_deposited(grid, density_kg_m3=args.density)
        args.output_dir.mkdir(parents=True, exist_ok=True)
        stem = args.input_file.stem
        prof_png = plot_central_profiles(
            grid,
            res.energy_kev,
            args.output_dir / f"{stem}_profiles_kev.png",
            sigma=res.energy_sigma_kev,
            unit_label="Energy Deposited (keV)",
        )
        slice_png = plot_orthogonal_slices(
            grid,
            grid.dose,
            args.output_dir / f"{stem}_dose_slices.png",
            cbar_label="Dose (Gy)",
        )
        report = {
            "file": str(args.input_file),
            "shape_nz_ny_nx": list(grid.shape),
            "uniform_grid": grid.is_uniform,
            "density_kg_m3": args.density,
            "total_energy_j": res.total_energy_j,
            "total_energy_sigma_j": res.total_energy_sigma_j,
            "total_energy_kev": res.total_energy_kev,
            "total_energy_sigma_kev": res.total_energy_sigma_kev,
            "total_energy_mev": res.total_energy_mev,
            "relative_uncertainty_pct": res.total_relative_uncertainty * 100.0,
            "profiles_plot": str(prof_png),
            "slices_plot": str(slice_png),
        }
        print(json.dumps(report, indent=2))
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
