# Physics & Software Integrity Audit Notes (`v2.0.0`)

During VMPRI-SQMS modernization of `3ddoseReading` (originally `3ddoseReading.ipynb`, May 2024), six concrete physical, geometric, and software defects were identified and resolved with full analytical verification.

---

## 1. Critical Double `1,000×` Dimensional Cancellation Audit (Fixed via CODATA 2022)

In the original 2024 notebook (`backup/original-pre-vmpri-2026-12-17`):
1. **Voxel volume conversion (`cm³ → m³`) used `0.001` (`10⁻³`) instead of `10⁻⁶`:**
   - Exact SI identity: $1\text{ cm}^3 = (10^{-2}\text{ m})^3 = 10^{-6}\text{ m}^3$.
   - Consequently, `voxel_mass` and `total_energy_deposited_J` were overstated by exactly **$1,000\times$** (e.g., `2.700865e-11 J` instead of the physically true `2.700865e-14 J`).
2. **Energy conversion (`J → keV`) used `6.242e12` instead of `6.241509074e15`:**
   - By the exact SI 2019 / CODATA 2022 definition ($e = 1.602176634 \times 10^{-19}\text{ C}$):
     - $1\text{ J} = 6.241509074460763 \times 10^{15}\text{ keV}$
     - $1\text{ J} = 6.241509074460763 \times 10^{12}\text{ MeV}$
   - Because `6.242e12` is the `J → MeV` factor ($1,000\times$ smaller than `J → keV`), the two $1,000\times$ errors **accidentally cancelled out in the `keV` output** (`168.588 keV` vs. true CODATA `168.575 keV` for $^{177}\text{Lu}$), while leaving the **Joule (`J`) output wrong by three orders of magnitude**.

**Fix in `v2.0.0`:** Both `CM3_TO_M3 = 1e-6` and `JOULE_TO_KEV = 1.0 / (1.602176634e-19 * 1e3)` are now exact CODATA 2022 constants verified by `tests/test_physics.py`. Both `J`, `keV`, and `MeV` outputs are now simultaneously dimensionally exact.

## 2. Multi-Line `.3ddose` Stream Parsing & `float64` Precision

- The legacy parser assumed all `nx * ny * nz` dose values resided on line 4 and all uncertainty values on line 5, crashing on multi-line wrapped `.3ddose` files produced by standard EGSnrc / `dosxyznrc` / `egs_brachy` runs.
- `read_3ddose` now parses arbitrary multi-line token streams in `float64` precision (measured `1.12×–5.84×` faster than legacy `float32` across `16³–64³` grids) and cross-validates identically (`0.0` diff) against `vmpri_lib.mc_parsers.read_egsnrc_3ddose`.
- Y-axis flipping (`flip_y`) is now explicit and `False` by default (matching native DOSXYZnrc coordinates), with `--flip-y` / `flip_y=True` available when legacy image orientation is needed.

## 3. Non-Uniform Voxel Grids & Heterogeneous Density Support

- Replaced single-voxel spacing (`x[1] - x[0]`) with exact per-voxel volumes `dz[:, None, None] * dy[None, :, None] * dx[None, None, :]` from `np.diff(edges)`.
- `calculate_energy_deposited` supports both uniform scalar density (`kg/m³`) and full 3D heterogeneous density arrays (`shape == (nz, ny, nx)`).

## 4. Propagated Monte Carlo Uncertainty & Execution Bugs Fixed

- Propagated relative uncertainty from `.3ddose` via independent voxel quadrature ($\sigma_E = \sqrt{\sum_i (E_i \cdot u_i)^2}$) and added `±1σ` shaded error bands to 1D physical-coordinate (`cm`) profiles.
- Fixed top-to-bottom `NameError` (`file_path` used before definition in original notebook) and center-index off-by-one (`edges.size // 2` → `nx // 2`, preventing `IndexError` on `1`-voxel axes).
