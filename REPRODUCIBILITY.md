# REPRODUCIBILITY.md
## "The Collateral Death Spiral in an Automated Economy"

---

## Random Seeds

| Use | Seed | Variable |
|-----|------|----------|
| All stochastic draws | `42` | `SEED = 42` in `simulate.py` |
| NumPy random generator | `np.random.default_rng(42)` | `rng` |
| SciPy optimization | deterministic (no stochastic) | — |

To reproduce exactly:
```python
import numpy as np
SEED = 42
rng = np.random.default_rng(SEED)
```

---

## Required Python Packages

| Package | Version tested | Purpose |
|---------|---------------|---------|
| `numpy` | ≥ 1.24 | Array operations, linear algebra |
| `scipy` | ≥ 1.10 | `linalg.ordqz`, `optimize.fsolve`, `stats.norm` |
| `pandas` | ≥ 2.0 | Tables and CSV output |
| `matplotlib` | ≥ 3.7 | All figures (non-interactive backend: `Agg`) |

**No other packages are used.** The simulation is entirely self-contained
with standard scientific Python.

Install with:
```bash
pip install numpy scipy pandas matplotlib
```
or with conda:
```bash
conda install numpy scipy pandas matplotlib
```

---

## How to Run

```bash
python simulate.py
```

Expected console output:
```
============================================================
  The Collateral Death Spiral in an Automated Economy
  Simulation Script — simulate.py
  Random seed: 42
============================================================
[1] Solving steady state...
[2] Building summary table...
[3] Linearizing system...
[4] Solving LRE system (QZ method)...
[5] Simulating DSGE IRFs...
[6] Generating Figure 1: DSGE IRFs...
[7] Generating Figure 2: Phase diagram...
[8] Generating Figure 3: Bifurcation diagram...
[9] Generating Figure 4: Transaction freeze...
[10] Generating bonus: Hysteresis figure...
[11] Spiral block: multi-trajectory simulation...
============================================================
  All outputs generated successfully.
============================================================
```

---

## Output Files

| File | Description |
|------|-------------|
| `fig_irfs.pdf` | Figure 1: DSGE IRFs (6-panel) |
| `fig_phase.pdf` | Figure 2: Phase diagram + spiral map |
| `fig_bifurcation.pdf` | Figure 3: Bifurcation diagram (SS vs ψ) |
| `fig_freeze.pdf` | Figure 4: Transaction volume and freeze index |
| `fig_hysteresis.pdf` | Bonus: Hysteresis illustration |
| `fig_trajectories.pdf` | Bonus: Multi-initial-condition trajectories |
| `table_ss.csv` | Steady-state moments table |
| `table_irfs.csv` | IRF data (all variables, all periods) |

---

## Estimated Runtime

| Task | Approximate time |
|------|-----------------|
| Steady state solver | < 1 second |
| Log-linearization | < 1 second |
| QZ decomposition | < 1 second |
| All figures | 5–15 seconds |
| **Total** | **< 30 seconds** |

Tested on: Apple M-series (macOS 14+), Python 3.11.

---

## LaTeX Compilation

To compile `paper.tex`:
```bash
pdflatex paper.tex
pdflatex paper.tex   # Run twice for cross-references
```

or with BibTeX (if references are added):
```bash
pdflatex paper.tex
bibtex paper
pdflatex paper.tex
pdflatex paper.tex
```

Requires a standard LaTeX distribution (TeX Live 2022+ or MiKTeX 22+)
with packages: `amsmath`, `amssymb`, `amsthm`, `geometry`, `hyperref`,
`booktabs`, `natbib`, `mathtools`, `thmtools`.

---

## Platform Information

- **Operating system:** macOS (Darwin 25.2.0) — also compatible with Linux/Windows
- **Python version:** 3.11+
- **Date produced:** 2026-02-19
- **Model:** Claude Sonnet 4.6 (claude-sonnet-4-6)

---

## Parameter Reproducibility

All model parameters are in the `Params` dataclass at the top of
`simulate.py`. To reproduce the baseline results, run with default
parameters. To perform robustness checks, modify `Params` fields directly:

```python
p = Params(psi=3.0, kappa=0.15)  # Higher risk sensitivity
```

All figures and tables are regenerated automatically.

---

## Notes on Numerical Precision

- The steady-state solver uses `scipy.optimize.fsolve` with tolerance
  `xtol=1e-12` by default.
- The QZ decomposition uses double-precision arithmetic throughout.
- Bifurcation computation sweeps `psi` over 300 grid points with
  `A` over 5000 grid points; finer grids can be set in `plot_bifurcation()`.
- The transaction freeze integral uses a LogNormal approximation for
  the income distribution; the parameters `y_mu=0.5, y_sigma=0.3`
  can be changed in `plot_freeze_index()`.
