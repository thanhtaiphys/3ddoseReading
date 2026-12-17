"""End-to-end plotting, PNG metadata, and CLI tests for egsnrc-3ddose."""

from __future__ import annotations

from pathlib import Path

from PIL import Image

from egsnrc_3ddose.cli import main as cli_main
from egsnrc_3ddose.cli import run_demo


def test_demo_pipeline_and_png_author_metadata(tmp_path: Path) -> None:
    summary = run_demo(tmp_path)
    assert float(summary["total_energy_kev"]) > 140.0
    assert float(summary["total_energy_kev"]) < 155.0

    for key in ("profiles_plot", "slices_plot"):
        p = Path(summary[key])
        assert p.exists() and p.stat().st_size > 10_000
        with Image.open(p) as im:
            assert im.info.get("Author") == "Thanh Tai Duong"


def test_cli_analyze_subcommand(tmp_path: Path) -> None:
    demo_dir = tmp_path / "demo"
    out_dir = tmp_path / "analyze_out"
    assert cli_main(["demo", "--output-dir", str(demo_dir)]) == 0
    rc = cli_main(
        [
            "analyze",
            str(demo_dir / "synthetic_water_dpk.3ddose"),
            "--density",
            "1000.0",
            "--output-dir",
            str(out_dir),
        ]
    )
    assert rc == 0
    assert (out_dir / "synthetic_water_dpk_profiles_kev.png").exists()
    assert (out_dir / "synthetic_water_dpk_dose_slices.png").exists()
