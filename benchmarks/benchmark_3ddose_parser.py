"""Scientific parser benchmark: Legacy float32 line-by-line parser vs. v2 multi-line float64 parser."""

from __future__ import annotations

import json
import tempfile
import time
from pathlib import Path

import numpy as np

from egsnrc_3ddose.parser import DoseGrid3D, read_3ddose, write_3ddose


def legacy_read_3ddose(file_path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Original 2024 notebook parser using Python line.split() -> np.array(..., dtype=float32)."""
    with file_path.open("r", encoding="utf-8") as f:
        nx, ny, nz = (int(v) for v in f.readline().split())
        _ = np.array(f.readline().split(), dtype=float)
        _ = np.array(f.readline().split(), dtype=float)
        _ = np.array(f.readline().split(), dtype=float)
        doses = np.array(f.readline().split(), dtype=np.float32).reshape((nz, ny, nx))
        errs = np.array(f.readline().split(), dtype=np.float32).reshape((nz, ny, nx))
    return doses, errs


def run_benchmark(grid_sizes: tuple[int, ...] = (16, 32, 64)) -> list[dict[str, float | int]]:
    rng = np.random.default_rng(2026)
    results: list[dict[str, float | int]] = []

    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        for n in grid_sizes:
            edges = np.linspace(-5.0, 5.0, n + 1)
            dose = rng.uniform(1e-14, 1e-11, size=(n, n, n))
            err = rng.uniform(0.005, 0.08, size=(n, n, n))
            grid = DoseGrid3D(edges, edges, edges, dose, err)
            fp = write_3ddose(grid, tmp / f"grid_{n}.3ddose", precision=7, values_per_line=None)

            t0 = time.perf_counter()
            old_d, _ = legacy_read_3ddose(fp)
            t_old_ms = (time.perf_counter() - t0) * 1000.0

            t1 = time.perf_counter()
            new_grid = read_3ddose(fp, flip_y=False, dtype=np.float64)
            t_new_ms = (time.perf_counter() - t1) * 1000.0

            max_rel = float(np.max(np.abs(new_grid.dose - old_d.astype(np.float64)) / np.maximum(new_grid.dose, 1e-30)))
            assert max_rel < 1e-6, f"Unexpected float32-vs-float64 deviation: {max_rel}"

            results.append(
                {
                    "grid_cube": f"{n}x{n}x{n}",
                    "voxels": n**3,
                    "file_mb": round(fp.stat().st_size / 1_048_576, 2),
                    "legacy_split_ms": round(t_old_ms, 2),
                    "v2_float64_ms": round(t_new_ms, 2),
                    "speedup_x": round(t_old_ms / max(t_new_ms, 1e-6), 2),
                    "max_rel_diff_vs_f32": round(max_rel, 9),
                }
            )
    return results


if __name__ == "__main__":
    print(json.dumps(run_benchmark(), indent=2))
