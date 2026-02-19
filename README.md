# The Collateral Death Spiral in an Automated Economy

> Nonlinear Credit Contraction, Endogenous Asset Collapse, and Capital Freeze under AI-Induced Income Volatility

[![Status](https://img.shields.io/badge/Status-Working%20Paper-orange?style=flat-square)](https://www.spboucher.ai)
[![Pages](https://img.shields.io/badge/Paper-41%20pages-blue?style=flat-square)](./paper.pdf)
[![Python](https://img.shields.io/badge/Python-3.11%2B-3776AB?style=flat-square&logo=python&logoColor=white)](./simulate.py)
[![License](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey?style=flat-square)](https://creativecommons.org/licenses/by/4.0/)
[![LaTeX](https://img.shields.io/badge/LaTeX-pdflatex-green?style=flat-square&logo=latex&logoColor=white)](./paper.tex)
[![Seed](https://img.shields.io/badge/Random%20Seed-42-purple?style=flat-square)]()
[![Figures](https://img.shields.io/badge/Figures-6-informational?style=flat-square)]()
[![Propositions](https://img.shields.io/badge/Propositions-8%20proved-success?style=flat-square)]()

---

## Authors

| Name | Affiliation | Contact |
|------|-------------|---------|
| **Simon-Pierre Boucher** | Faculté des sciences de l'administration (FSA), Université Laval | [spbou4@ulaval.ca](mailto:spbou4@ulaval.ca) · [spbou4@protonmail.com](mailto:spbou4@protonmail.com) · [www.spboucher.ai](https://www.spboucher.ai) |
| **Claude Sonnet** | Anthropic | AI research assistant — mathematical derivations, model structure, numerical implementation |

---

## Abstract

We develop a macro-finance theory of how AI-driven automation amplifies
borrowing constraints through an endogenous **collateral death spiral**.
Automation raises idiosyncratic earnings risk → lenders tighten LTV ratios →
collateral prices fall → borrowing capacity contracts further.
Under calibrated parameters, a 1% automation shock generates a 10–20% fall
in collateral values and a disproportionate collapse in transaction volume
(**transaction freeze**) before prices visibly move.
Multiple equilibria and hysteresis arise in a non-trivial parameter region.

---

## Key Results

| Metric | Value |
|--------|-------|
| Propositions proved | 8 (5 baseline + 3 DSGE) |
| Death spiral condition | `δ·|Φ'(A*)| ≥ 2` |
| Bifurcation at | `ψ* ≈ 1.5` (saddle-node) |
| Freeze Index `FI_t > 1` | Periods 1–10 after shock |
| Welfare cost `ω` | ~1.5% permanent consumption per 10% LTV drop |
| Steady-state LTV `m*` | 72.1% (target: 70–75%) |
| Consumption/output `C*/Y*` | 76.5% |

---

## Model Overview

```
AI Automation A_t
      │
      ▼  [κ = automation-risk loading]
Income variance σ²_y = σ₀² + κ·A_t
      │
      ▼  [ψ = risk sensitivity]
Credit multiplier λ_t = λ₀·exp(−ψ·σ²_y)
      │
      ▼  [θ = price-debt multiplier]
Asset price P_t = Φ(A_t) = θ·λ_t·w(A_t)
      │
      ▼  [δ = feedback parameter]
Automation slowdown A_{t+1} = A_t + g − δ·Φ(A_t)
      └─────────────────────────────────────────┘
                    DEATH SPIRAL
```

---

## Repository Structure

```
paper3/
├── paper.tex              # Full LaTeX paper (41 pages)
├── paper.pdf              # Compiled PDF
├── simulate.py            # End-to-end Python simulation
├── KEY_MECHANISMS.md      # 1-page mechanism memo
├── REPRODUCIBILITY.md     # Seeds, runtime, packages
├── fig_irfs.pdf           # Figure 1: DSGE IRFs
├── fig_phase.pdf          # Figure 2: Phase diagram
├── fig_bifurcation.pdf    # Figure 3: Bifurcation diagram
├── fig_freeze.pdf         # Figure 4: Transaction freeze
├── fig_hysteresis.pdf     # Bonus: Hysteresis illustration
├── fig_trajectories.pdf   # Bonus: Multi-trajectory paths
├── table_ss.csv           # Steady-state moments
└── table_irfs.csv         # IRF data
```

---

## Quick Start

### Compile the paper (requires MacTeX / TeX Live 2022+)
```bash
pdflatex paper.tex
pdflatex paper.tex   # run twice for cross-references
```

### Run the simulation (requires Python 3.11+)
```bash
pip install numpy scipy pandas matplotlib
python simulate.py
```

Expected output: 6 figures + 2 CSV tables in under 30 seconds.

---

## Calibration Highlights

| Parameter | Value | Target |
|-----------|-------|--------|
| `β` (discount factor) | 0.99 | 4% annual rate |
| `γ` (RRA) | 2.0 | Standard |
| `α` (capital share) | 0.33 | US NIPA |
| `m̄` (max LTV) | 0.75 | US mortgage average |
| `ψ` (risk sensitivity) | 2.0 | 5–10 pp LTV per SD risk |
| `κ` (automation-risk loading) | 0.10 | Variance elasticity |
| `σ_A` (automation shock SD) | 1% | Quarterly |
| `ρ_A` (automation persistence) | 0.90 | AR(1) fit |

---

## Paper Structure

1. Introduction
2. Related Literature
3. Stylized Facts and Theoretical Targets
4. Baseline Spiral Model
5. Analytical Results (5 propositions with full proofs)
6. Recursive Formulation (Bellman, RCE, constrained inefficiency)
7. DSGE Extension (HH, firm, bank, HANK-lite)
8. DSGE Analytical Results (3 DSGE propositions)
9. Calibration
10. Numerical Solution (Layer 1: linear DSGE; Layer 2: nonlinear spiral)
11. Simulation Results (IRFs, phase diagram, bifurcation, freeze)
12. Welfare and Policy Counterfactuals
13. Conclusion
14. Appendices (bank microfoundation, full linearization, solver)
15. References (25 cited works)

---

## Reproducibility

- **Seed**: `SEED = 42` (all stochastic draws)
- **Runtime**: < 30 seconds on Apple M-series
- **Dependencies**: `numpy ≥ 1.24`, `scipy ≥ 1.10`, `pandas ≥ 2.0`, `matplotlib ≥ 3.7`
- See [`REPRODUCIBILITY.md`](./REPRODUCIBILITY.md) for full details.

---

## Citation

```bibtex
@article{boucher2026spiral,
  title   = {The Collateral Death Spiral in an Automated Economy:
             Nonlinear Credit Contraction, Endogenous Asset Collapse,
             and Capital Freeze under {AI}-Induced Income Volatility},
  author  = {Boucher, Simon-Pierre and {Claude Sonnet (Anthropic)}},
  year    = {2026},
  month   = {February},
  note    = {Working Paper, Universit\'e Laval (FSA)},
  url     = {https://www.spboucher.ai}
}
```

---

*Working Paper — February 2026 · Université Laval (FSA)*
