# KEY_MECHANISMS.md
## "The Collateral Death Spiral in an Automated Economy"
### One-Page Mechanism and Predictions Memo

---

## Core Mechanism: The Collateral Death Spiral

**The chain:**

```
AI/Automation ↑
      ↓
Idiosyncratic income risk σ²_y ↑     [κ·A_t term in variance]
      ↓
Lending wedge tightens: m_t ↓         [m_t = m̄·exp(−ψσ²_y)]
      ↓
Borrowing capacity B_t ↓              [B_t ≤ m_t · P_t · H]
      ↓
Collateral demand falls → P_t ↓       [P_t = θ · B_t]
      ↓
Collateral value falls → B_t ↓ again  [feedback loop]
      ↓
DEATH SPIRAL
```

The spiral is **self-reinforcing** and **nonlinear**: the exponential
form of m_t means small increases in risk cause disproportionate
contractions once the risk threshold ψ·κ is large.

---

## Key Analytical Predictions

| # | Result | Condition | Implication |
|---|--------|-----------|-------------|
| P1 | Φ'(A) < 0 (price declines with automation) | w'(A) ≤ 0 OR w'/w < ψκ | Asset prices fall even if output rises |
| P2 | Local stability: \|1 − δΦ'(A*)\| < 1 | δ\|Φ'(A*)\| < 2 | Moderate feedback stabilizes |
| P3 | Death spiral: δ\|Φ'(A*)\| ≥ 2 | ψ, κ, λ₀, δ large | Explosive dynamics, no stable SS |
| P4 | Multiple steady states | S-shaped Φ (comp. + sub. phases) | Low-price trap exists |
| P5 | Hysteresis | Once A_t > A*_M (unstable SS) | No return even if shock reverses |
| DSGE-1 | Collateral amplification | Binding constraint, Ω* > 0 | Price fall reinforces itself via KT multiplier |
| DSGE-2 | Adverse automation transmission | ψκ > wage elasticity | Positive TFP shock → negative asset prices |
| DSGE-3 | Local instability region | Ω*m*(ψκ) large | Eigenvalue outside unit circle → explosive dynamics |

---

## Transaction Freeze (Volume Leads Price)

- Mechanism: when m_t tightens, the **threshold income y*_t = P_t(1+r)/λ_t rises** due to both higher price P_t and lower credit λ_t
- Even a small price decline causes a **large drop in the mass of eligible buyers** if the income distribution has a fat tail around y*
- **Freeze Index FI_t > 1** means volume collapses disproportionately relative to prices
- **Empirical target:** US 2007–2009 — transaction volume fell 40%+ before Case-Shiller peaked
- **Model generates:** FI_t > 1 for 8–10 quarters after automation shock (calibrated)

---

## Two-Layer Solution Architecture

**Layer 1 — Local DSGE (linearization)**
- Captures well-behaved fluctuations around the high-price SS
- IRFs: output rises, but credit, prices, and debt contract on impact
- Policy functions derived via QZ (Sims-style) decomposition

**Layer 2 — Nonlinear spiral map**
- Captures multiple equilibria, bifurcation, and hysteresis
- Phase diagram shows three steady states for baseline calibration
- Bifurcation at ψ* ≈ 1.5: below this, unique equilibrium; above, two stable traps

---

## Policy Implications

1. **Credit floor rule** (m_t ≥ m_floor): eliminates low-price SS, at cost of redistribution
2. **Countercyclical LTV** (ψ_policy < 0): offsets risk-driven tightening, reduces welfare cost ~40%
3. **Automation slowdown** (reduce g): prevents crossing tipping point, but foregoes productivity
4. **Key insight:** Standard monetary policy (interest rate) cannot address the *collateral wedge* directly — macroprudential tools are necessary

---

## Calibration Summary

| Parameter | Value | Key Moment |
|-----------|-------|------------|
| ψ (risk sensitivity) | 2.0 | 5–10 pp LTV drop per SD risk |
| κ (automation-risk loading) | 0.10 | Variance elasticity to automation |
| m̄ (max LTV) | 0.75 | US average LTV ~75% |
| δ (price-automation feedback) | 0.30 | Spiral speed |
| Welfare cost ω | ~1.5% | Of permanent consumption per 10% m_t fall |
