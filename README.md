# 3ddoseReading (`egsnrc-3ddose`) — Verified EGSnrc / DOSXYZnrc `.3ddose` Parser, Energy Calculator & Visualizer

[![PyPI](https://img.shields.io/pypi/v/egsnrc-3ddose.svg)](https://pypi.org/project/egsnrc-3ddose/)
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/thanhtaiphys/3ddoseReading/blob/main/notebooks/quickstart_colab.ipynb)
[![CI](https://github.com/thanhtaiphys/3ddoseReading/actions/workflows/ci.yml/badge.svg)](https://github.com/thanhtaiphys/3ddoseReading/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776AB)](pyproject.toml)
[![EGSnrc / DOSXYZnrc](https://img.shields.io/badge/Monte%20Carlo-EGSnrc%20%2F%20DOSXYZnrc-0A66C2)](https://thanhtaiduong.com/research/monte-carlo-simulation-medical-physics-egsnrc-phits-topas/)

Clean, fast, **CODATA 2022-verified** Python package and CLI for reading **EGSnrc / DOSXYZnrc / `egs_brachy`** ASCII `.3ddose` files, integrating voxel-level and total deposited energy (`J`, `keV`, `MeV`) with Monte Carlo uncertainty propagation, and generating publication-ready 1D physical profiles and 2D orthogonal dose slices.

Designed for **radiotheranostics dose-point-kernel (DPK)** analysis ($^{177}\text{Lu}$, $^{67}\text{Cu}$, $^{47}\text{Sc}$, $^{161}\text{Tb}$, $^{90}\text{Y}$) and **external-beam / brachytherapy Monte Carlo dosimetry**.

---

## Key Capabilities

- **Standards-compliant `.3ddose` parser (`parser.py`):** Reads both single-line and arbitrarily wrapped multi-line ASCII `.3ddose` files (NRCC Report PIRS-794revB) in full `float64` precision via fast tokenized NumPy array conversion, with strict dimension and monotonicity checks.
- **Non-uniform & heterogeneous phantom support (`physics.py`):** Computes exact per-voxel volumes $\Delta x_i \Delta y_j \Delta z_k$ for non-uniform rectilinear grids and supports scalar or 3D heterogeneous mass-density arrays ($\text{kg/m}^3$).
- **CODATA 2022 exact SI energy integration & uncertainty propagation:**
  - $m_i\;[\text{kg}] = \rho_i\;[\text{kg/m}^3] \times V_i\;[\text{cm}^3] \times 10^{-6}$
  - $E_i\;[\text{J}] = D_i\;[\text{Gy}] \times m_i\;[\text{kg}]$
  - $E_i\;[\text{keV}] = E_i\;[\text{J}] / (1.602176634 \times 10^{-19} \times 10^3)$
  - Quadrature total statistical uncertainty: $\sigma_E = \sqrt{\sum_i (|E_i| \cdot u_i)^2}$
- **Publication-grade visualizations (`plotting.py`):** 3-panel X/Y/Z central-axis profiles in physical `cm` coordinates with shaded $\pm 1\sigma$ MC uncertainty bands, plus 3-panel Axial (XY) / Coronal (XZ) / Sagittal (YZ) 2D dose maps at 300 DPI.
- **Self-contained synthetic demo & CI:** Run `egsnrc-3ddose demo` out of the box with no external `.3ddose` files required.

> **Important v2.0.0 Physics Audit Disclosure:** During VMPRI-SQMS verification of the original May 2024 notebook, two cancelling $1,000\times$ unit conversion errors were identified and fixed (`0.001` vs. $10^{-6}\text{ m}^3/\text{cm}^3$ and `6.242e12` vs. $6.241509 \times 10^{15}\text{ keV/J}$). Both `J`, `keV`, and `MeV` outputs are now simultaneously exact. See [`docs/PHYSICS_AUDIT_NOTES.md`](docs/PHYSICS_AUDIT_NOTES.md) for the full dimensional proof.

---

## Repository Structure

```text
3ddoseReading/
├── src/egsnrc_3ddose/
│   ├── parser.py          # Vectorized multi-line .3ddose reader & writer (DoseGrid3D)
│   ├── physics.py         # CODATA 2022 energy integration, quadrature sigma, profiles & slices
│   ├── plotting.py        # 300 DPI 1D profiles (±1σ bands) & 2D orthogonal slices (cm axes)
│   └── cli.py             # Unified `egsnrc-3ddose` CLI (`analyze`, `demo`)
├── notebooks/
│   └── 3ddoseReading_tutorial.ipynb  # Clean, runnable tutorial notebook
├── tests/                 # Parser, CODATA physics, uncertainty, plotting & CLI tests
├── benchmarks/            # Legacy float32 line-by-line vs. v2 float64 multi-line parser benchmark
├── docs/                  # VMPRI-SQMS Physics & Software Integrity Audit Notes
├── .github/workflows/     # Multi-version Python CI (ruff + pytest + demo)
├── CITATION.cff           # Machine-readable software citation metadata
├── LICENSE                # MIT License
└── pyproject.toml         # PEP 621 / PEP 639 package configuration
```

---

## Installation

Install directly from [PyPI](https://pypi.org/project/egsnrc-3ddose/):

```bash
pip install egsnrc-3ddose
```

Or install from source for development:

```bash
git clone https://github.com/thanhtaiphys/3ddoseReading.git
cd 3ddoseReading
pip install -e .

# With lint and test tools
pip install -e ".[dev]"
```

---

## Quickstart

### 1. Run the Self-Contained Synthetic Water DPK Demo

```bash
egsnrc-3ddose demo --output-dir outputs/demo_3ddose
```

### 2. Analyze Any EGSnrc / DOSXYZnrc `.3ddose` File via CLI

```bash
egsnrc-3ddose analyze DPK_Lu177.3ddose --density 1000.0 --output-dir outputs/lu177
```

### 3. Python API Example

```python
from egsnrc_3ddose import read_3ddose, calculate_energy_deposited
from egsnrc_3ddose.plotting import plot_central_profiles, plot_orthogonal_slices

grid = read_3ddose("DPK_Lu177.3ddose")
res = calculate_energy_deposited(grid, density_kg_m3=1000.0)

print(f"Grid shape (nz, ny, nx): {grid.shape}")
print(f"Total energy: {res.total_energy_j:.6e} +/- {res.total_energy_sigma_j:.2e} J")
print(f"Total energy: {res.total_energy_kev:.3f} +/- {res.total_energy_sigma_kev:.3f} keV")

plot_central_profiles(grid, res.energy_kev, "outputs/profiles_kev.png", sigma=res.energy_sigma_kev)
plot_orthogonal_slices(grid, grid.dose, "outputs/dose_slices.png")
```

---

## Verification & Benchmarks

```bash
pytest
python benchmarks/benchmark_3ddose_parser.py
```

*(The original May 2024 notebook remains preserved unaltered on Git branch `backup/original-pre-vmpri-2026-12-17`.)*

---

## References

1. Walters B, Kawrakow I, Rogers DWO. *DOSXYZnrc Users Manual*, NRCC Report PIRS-794revB (National Research Council Canada).
2. Tiesinga E, Mohr PJ, Newell DB, Taylor BN. *CODATA Recommended Values of the Fundamental Physical Constants* (SI 2019 exact elementary charge $e = 1.602176634 \times 10^{-19}\text{ C}$).

---

## License

Released under the [MIT License](LICENSE).

<!-- canonical-academic-profile-start -->
---

### Author & Canonical Academic Reference

`EGSnrc` `.3ddose` Monte Carlo dose-file parser and energy-deposition toolkit developed by **Thanh-Tai Duong, Ph.D.** · [Monte Carlo Simulation in Medical Physics Guide (EGSnrc / PHITS / OpenTOPAS)](https://thanhtaiduong.com/research/monte-carlo-simulation-medical-physics-egsnrc-phits-topas/) · [Interactive 3D Monte Carlo Transport Lab](https://thanhtaiduong.com/mc-3d/).

- **Author:** Thanh-Tai Duong, Ph.D. (Thanh Tai Duong · TS. Dương Thanh Tài)
- **Official Website:** [https://thanhtaiduong.com/](https://thanhtaiduong.com/)
- **Publications:** [https://thanhtaiduong.com/publications/](https://thanhtaiduong.com/publications/)
- **ORCID:** [0000-0001-7276-8105](https://orcid.org/0000-0001-7276-8105) · **Google Scholar:** [Profile](https://scholar.google.com/citations?hl=en&user=D_fwrx4AAAAJ) · **Semantic Scholar:** [2189581273](https://www.semanticscholar.org/author/Thanh-Tai-Duong/2189581273) · **OpenAlex:** [A5063326025](https://openalex.org/authors/A5063326025) · **Web of Science:** [U-9445-2018](https://www.webofscience.com/wos/author/record/U-9445-2018)
<!-- canonical-academic-profile-end -->
