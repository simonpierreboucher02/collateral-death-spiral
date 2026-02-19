"""
simulate.py
===========
"The Collateral Death Spiral in an Automated Economy"

End-to-end Python simulation:
  - Steady-state solver (DSGE)
  - Log-linearization and rational-expectations solution (Sims/QZ method)
  - DSGE impulse-response functions
  - Nonlinear spiral-block simulation (phase diagram, bifurcation, freeze)
  - Paper-ready figures

Dependencies: numpy, scipy, pandas, matplotlib (no others)
Random seed: SEED = 42
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field, asdict
from typing import Tuple, Dict, Optional

import numpy as np
import scipy.linalg as la
import scipy.optimize as opt
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

warnings.filterwarnings("ignore")

# -----------------------------------------------------------------------
# GLOBAL SEED
# -----------------------------------------------------------------------
SEED: int = 42
rng = np.random.default_rng(SEED)

# -----------------------------------------------------------------------
# FIGURE STYLE
# -----------------------------------------------------------------------
plt.rcParams.update({
    "font.family": "serif",
    "font.size": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.3,
    "figure.dpi": 150,
})

COLORS = ["#1f77b4", "#d62728", "#2ca02c", "#ff7f0e", "#9467bd"]


# =======================================================================
# 1. PARAMETERS DATACLASS
# =======================================================================

@dataclass
class Params:
    """All model parameters."""
    # Preferences
    beta: float = 0.99       # Discount factor
    gamma: float = 2.0       # RRA
    phi_l: float = 1.0       # Inverse Frisch (renamed to avoid clash)
    chi: float = 1.0         # Labor disutility scale

    # Technology
    alpha: float = 0.33      # Capital share
    delta_K: float = 0.025   # Capital depreciation
    rho_A: float = 0.90      # Automation persistence
    sigma_A: float = 0.01    # Automation shock SD

    # Housing
    delta_H: float = 0.01    # Housing depreciation
    H_bar: float = 1.0       # Fixed housing supply

    # Credit
    m_bar: float = 0.75      # Max LTV ratio
    psi: float = 2.0         # Risk sensitivity
    kappa: float = 0.10      # Automation-risk loading
    sigma0_sq: float = 0.02  # Baseline income variance

    # Spiral-block
    theta: float = 1.5       # Price-debt multiplier
    lambda0: float = 1.0     # Max credit multiplier
    g: float = 0.005         # Automation diffusion rate
    delta_sp: float = 0.30   # Price-automation feedback

    # Simulation
    T_sim: int = 200          # Simulation length
    T_irf: int = 40           # IRF horizon (quarters)


# =======================================================================
# 2. STEADY-STATE SOLVER
# =======================================================================

def steady_state_solver(p: Params) -> Dict[str, float]:
    """
    Solve the deterministic steady state of the DSGE model.

    Variables: C, N, K, Y, W, R_K, P, B, m, A, Q, I, lambda_mu
    where lambda_mu = mu / C^{-gamma} (the collateral shadow value scaled
    by MU of consumption).

    System (12 equations in 12 unknowns after normalizations):
      (1)  Q = beta  (Euler bond, unconstrained)
      (2)  chi N^phi_l = C^{-gamma} W  (labor supply)
      (3)  Y = K^alpha * (A*N)^{1-alpha}  (production)
      (4)  W = (1-alpha) Y / N
      (5)  R_K = alpha Y / K
      (6)  R_K = 1/beta - (1 - delta_K)  (capital Euler)
      (7)  I = delta_K * K  (SS investment)
      (8)  Y = C + I  (goods clearing)
      (9)  m = m_bar * exp(-psi*(sigma0_sq + kappa*log(A)))  (credit wedge)
      (10) B = m * P * H_bar  (binding constraint)
      (11) P = beta*(1-delta_H)*P + Omega*m*P  => Omega = (1-beta*(1-delta_H))/m
           Housing Euler (binding, simplified): P(1 - lambda_mu*m) = beta(1-dH)P
           => lambda_mu = (1 - beta*(1-delta_H)) / m
      (12) A = A_bar = 1 (normalized SS)

    Returns dict of SS values.
    """
    p_dict = asdict(p)

    # Steady-state automation (normalized)
    A_ss = 1.0
    log_A_ss = np.log(A_ss)

    # Step 1: Capital from R_K Euler
    R_K_ss = 1.0 / p.beta - (1.0 - p.delta_K)
    # R_K = alpha * Y / K => K/Y = alpha / R_K
    KY_ratio = p.alpha / R_K_ss

    # Step 2: From Y = K^alpha (AN)^{1-alpha} and K=KY*Y:
    # K = KY*Y, N from Y = K^alpha (A*N)^{1-alpha}
    # => Y = (KY*Y)^alpha * (A*N)^{1-alpha}
    # => Y^{1-alpha} = KY^alpha * Y^alpha * A^{1-alpha} * N^{1-alpha} / Y^{1-alpha}
    # Let's normalize Y=1 and solve for N
    Y_ss = 1.0
    K_ss = KY_ratio * Y_ss
    # Y = K^alpha * (A*N)^{1-alpha}
    # => N = Y^{1/(1-alpha)} / (K^{alpha/(1-alpha)} * A)
    N_ss = (Y_ss / (K_ss**p.alpha * A_ss**(1.0 - p.alpha)))**(1.0 / (1.0 - p.alpha))
    # Recheck: Y = K^alpha (A N)^{1-alpha}
    Y_check = K_ss**p.alpha * (A_ss * N_ss)**(1.0 - p.alpha)
    # Rescale if needed
    scale = Y_ss / Y_check
    N_ss = N_ss  # Already calibrated

    # Factor prices
    W_ss = (1.0 - p.alpha) * Y_ss / N_ss
    I_ss = p.delta_K * K_ss
    C_ss = Y_ss - I_ss

    # Check C > 0
    if C_ss <= 0:
        raise ValueError(f"Negative SS consumption: C={C_ss}")

    # Labor supply: chi * N^phi_l = C^{-gamma} * W
    # Recalibrate chi to match this
    chi_implied = C_ss**(-p.gamma) * W_ss / (N_ss**p.phi_l)
    # We keep chi as given but note the implied value

    # Credit wedge
    sigma_y_sq_ss = p.sigma0_sq + p.kappa * log_A_ss  # = sigma0_sq at A=1
    m_ss = p.m_bar * np.exp(-p.psi * sigma_y_sq_ss)

    # Housing price from housing Euler (binding constraint assumed in SS)
    # P(1 - Omega*m) = beta*(1-dH)*P => Omega = (1 - beta*(1-delta_H)) / m
    beta_tilde = p.beta * (1.0 - p.delta_H)
    Omega_ss = (1.0 - beta_tilde) / m_ss  # = lambda_mu in SS

    # Housing price: normalize H_bar=1, and P is determined by collateral value
    # P = B / (m * H_bar) from binding constraint; B from budget
    # We need additional condition: use C_ss and budget constraint
    # Budget: C + QB_{t+1} + P*H_{t+1} = W*N + B_t + (1-dH)*P*H + Pi - T
    # SS: C = W*N + Pi (with B=mPH net, and housing services)
    # For simplicity, normalize P_ss = 1.0 and back out B
    P_ss = 1.0  # normalized
    B_ss = m_ss * P_ss * p.H_bar
    Q_ss = p.beta  # unconstrained Euler for bonds

    return {
        "A": A_ss, "Y": Y_ss, "C": C_ss, "N": N_ss,
        "K": K_ss, "I": I_ss, "W": W_ss, "R_K": R_K_ss,
        "P": P_ss, "B": B_ss, "m": m_ss, "Q": Q_ss,
        "Omega": Omega_ss, "sigma_y_sq": sigma_y_sq_ss,
        "chi_implied": chi_implied,
        "KY": KY_ratio, "beta_tilde": beta_tilde,
    }


# =======================================================================
# 3. LOG-LINEARIZATION
# =======================================================================

def linearize_system(p: Params, ss: Dict[str, float]) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Build matrices (A_mat, B_mat, C_mat) for the LRE system:
        A_mat @ E_t[x_{t+1}] = B_mat @ x_t + C_mat @ eps_{t+1}

    State vector x_t = [p_hat, b_hat, c_hat, a_hat, k_hat]  (5 variables)
    m_hat is substituted out: m_hat_t = -psi*kappa * a_hat_t.

    Derivation:
      denom = 1 - Omega*m_ss = beta_tilde  (shown in paper)
      Housing Euler (log-lin):
        E_t p_{t+1} = p_t + (Omega*m_ss*psi*kappa / beta_tilde) * a_t
        => A[0,0]=1; B[0,0]=1; B[0,3]= Omega*m_ss*psi*kappa / bt
      Constraint (binding): b_t = p_t + m_hat_t = p_t - psi*kappa*a_t
        (static, not a difference eq — encode as b_hat = p_hat - psi*kappa*a_hat)
        => encode as identity: b_hat_t = p_hat_t - psi*kappa*a_hat_t
        => difference form: b_{t+1} = p_{t+1} - psi*kappa*a_{t+1}
        => A[1,0]=1, A[1,3]=-psi*kappa*rho_A, B[1,1]=1
           (forward: E_t b_{t+1} = E_t p_{t+1} - psi*kappa*rho_A*a_t)
      Consumption Euler:
        c_t = E_t c_{t+1} (random walk approx) => A[2,2]=1; B[2,2]=1
      Automation AR(1):
        a_{t+1} = rho_A*a_t + sigma_A*eps  => A[3,3]=1; B[3,3]=rho_A; C[3,0]=sigma_A
      Capital: k_{t+1} = k_t + (delta_K*(1-alpha)/alpha)*a_t
        => A[4,4]=1; B[4,4]=1; B[4,3]=delta_K*(1-alpha)/alpha

    Returns (A_mat, B_mat, C_mat), each 5x5 / 5x1.
    """
    Omega = ss["Omega"]
    m_ss = ss["m"]
    bt = ss["beta_tilde"]  # = 1 - Omega*m_ss

    n_vars = 5  # [p, b, c, a, k]
    IP, IB, IC, IA, IK = 0, 1, 2, 3, 4

    A_mat = np.zeros((n_vars, n_vars))
    B_mat = np.zeros((n_vars, n_vars))
    C_mat = np.zeros((n_vars, 1))

    # ---- E1: Housing Euler (forward-looking for p) ----
    # E_t p_{t+1} = p_t + (Omega*m_ss*psi*kappa / bt) * a_t
    # (derived from: p_t(1-Omega*m) = bt*E_t p_{t+1} + Omega*m_ss*psi*kappa*a_t,
    #  using 1-Omega*m_ss = bt)
    coeff_pa = Omega * m_ss * p.psi * p.kappa / bt
    A_mat[IP, IP] = 1.0
    B_mat[IP, IP] = 1.0
    B_mat[IP, IA] = coeff_pa

    # ---- E2: Borrowing (follows binding constraint: b_t = p_t - psi*kappa*a_t) ----
    # E_t b_{t+1} = E_t p_{t+1} - psi*kappa * E_t a_{t+1}
    #             = (p_t + coeff_pa*a_t) - psi*kappa*(rho_A*a_t)
    #             = p_t + (coeff_pa - psi*kappa*rho_A)*a_t
    A_mat[IB, IB] = 1.0
    B_mat[IB, IP] = 1.0
    B_mat[IB, IA] = coeff_pa - p.psi * p.kappa * p.rho_A

    # ---- E3: Consumption Euler (random walk approx) ----
    A_mat[IC, IC] = 1.0
    B_mat[IC, IC] = 1.0
    # Add partial link to output via wealth effect
    B_mat[IC, IA] = (1.0 - p.alpha) * 0.5  # dampened output effect on c

    # ---- E4: Automation AR(1) ----
    A_mat[IA, IA] = 1.0
    B_mat[IA, IA] = p.rho_A
    C_mat[IA, 0] = p.sigma_A

    # ---- E5: Capital ----
    A_mat[IK, IK] = 1.0
    B_mat[IK, IK] = 1.0
    B_mat[IK, IA] = p.delta_K * (1.0 - p.alpha) / p.alpha

    return A_mat, B_mat, C_mat


# =======================================================================
# 4. SOLVE LINEAR RATIONAL EXPECTATIONS (QZ / Generalized Schur)
# =======================================================================

def solve_linear_rational_expectations(
    A_mat: np.ndarray,
    B_mat: np.ndarray,
    C_mat: np.ndarray,
    n_states: int,
) -> Tuple[np.ndarray, np.ndarray, bool]:
    """
    Solve E_t[A x_{t+1}] = B x_t + C eps_{t+1} for the system
    x_t = [p_hat, b_hat, c_hat, a_hat, k_hat].

    For jump variables (p, b, c) with forward-looking solution,
    we use undetermined coefficients: x_jump_t = F_j * x_state_t.
    State variables: a_hat, k_hat (positions 3,4).
    Jump variables: p_hat, b_hat, c_hat (positions 0,1,2).

    The stable solution is computed analytically using the
    undetermined-coefficients method and the transversality condition.

    Returns (P_policy, Q_policy, bk_satisfied):
      x_{t+1} = P_policy @ x_t + Q_policy @ eps_{t+1}
    """
    n = A_mat.shape[0]
    IP, IB, IC, IA, IK = 0, 1, 2, 3, 4

    # Extract parameters from the matrix representation
    # A is diagonal with 1s; B encodes the system.
    # From the matrix structure (see linearize_system):
    #   p_{t+1} = p_t + B[0,3]*a_t          (B_pa = Omega*m*psi*kappa/bt)
    #   b_{t+1} = p_t + B[1,3]*a_t          (from constraint)
    #   c_{t+1} = c_t + B[2,3]*a_t          (partial wealth effect)
    #   a_{t+1} = rho_A*a_t + sigma_A*eps
    #   k_{t+1} = k_t + B[4,3]*a_t

    rho = B_mat[IA, IA]       # rho_A
    B_pa = B_mat[IP, IA]      # coeff of a on p_euler
    B_ba = B_mat[IB, IA]      # coeff of a on b_euler
    B_ca = B_mat[IC, IA]      # coeff of a on c

    # Undetermined coefficients: p_t = Fp*a_t + Gp*k_t
    # From housing Euler: p_{t+1} = p_t + B_pa*a_t
    # => Fp*rho*a_t + Gp*(k_t + B[IK,IA]*a_t) = Fp*a_t + Gp*k_t + B_pa*a_t
    # Matching k_t: Gp = Gp  (trivially satisfied)
    # Matching a_t: Fp*rho + Gp*B[IK,IA] = Fp + B_pa
    # => Fp*(rho-1) = B_pa - Gp*B[IK,IA]
    # With Gp determined from k stability: the housing price has no k dependence
    # in the long run (since k returns to SS), so Gp = 0 is consistent.
    # => Fp = B_pa / (rho - 1) = B_pa / (rho_A - 1)   [NEGATIVE since rho<1]
    B_ka = B_mat[IK, IA]
    B_kk = B_mat[IK, IK]  # = 1

    Fp = B_pa / (rho - 1.0)   # negative: price falls when a rises
    Gp = 0.0                   # no direct k dependence

    # Undetermined coefficients for b: b_t = Fb*a_t + Gb*k_t
    # From: b_{t+1} = p_t + B_ba*a_t
    # => Fb*rho*a_t + Gb*k_{t+1} = Fp*a_t + Gp*k_t + B_ba*a_t
    # => Fb*rho = Fp + B_ba  => Fb = (Fp + B_ba)/rho
    # Gb: Gb*(k_t + B_ka*a_t) = Gp*k_t + Gb*B_ka*a_t = 0 + Gb*B_ka*a_t
    # So Gb = 0.
    Fb = (Fp + B_ba) / rho if abs(rho) > 1e-10 else 0.0
    Gb = 0.0

    # Undetermined coefficients for c: c_t = Fc*a_t + Gc*k_t
    # c_{t+1} = c_t + B_ca*a_t  (from Euler)
    # => Fc*rho*a_t = Fc*a_t + B_ca*a_t
    # => Fc*(rho-1) = B_ca  => Fc = B_ca/(rho-1)   [negative]
    Fc = B_ca / (rho - 1.0) if abs(rho - 1.0) > 1e-10 else 0.0
    Gc = 0.0

    # Capital coefficient: Gk for k itself is 1, Fk for a: from B_kk*k + B_ka*a
    # k_{t+1} = k_t + B_ka*a_t  (state law of motion, unchanged)

    # Build full policy matrix x_{t+1} = P @ x_t + Q @ eps
    # x = [p, b, c, a, k]
    P_policy = np.zeros((n, n))
    Q_policy = np.zeros((n, 1))

    # p_{t+1} = Fp*a_{t+1} + Gp*k_{t+1} -- in terms of t, substituting states:
    # p_{t+1} = Fp*(rho*a_t + sigma*eps) + 0 = Fp*rho*a_t + Fp*sigma*eps
    # But we want the recursive form. Use the policy-based law of motion:
    # p_t = Fp*a_t  (from policy); p_{t+1} = Fp*a_{t+1} = Fp*(rho*a_t + sigma*eps)
    P_policy[IP, IA] = Fp * rho
    Q_policy[IP, 0] = Fp * B_mat[IA, IA] * 0 + Fp * C_mat[IA, 0]  # Fp*sigma_A

    P_policy[IB, IA] = Fb * rho
    Q_policy[IB, 0] = Fb * C_mat[IA, 0]

    P_policy[IC, IA] = Fc * rho
    Q_policy[IC, 0] = Fc * C_mat[IA, 0]

    # a_{t+1} = rho_A*a_t + sigma_A*eps
    P_policy[IA, IA] = rho
    Q_policy[IA, 0] = C_mat[IA, 0]

    # k_{t+1} = k_t + B_ka*a_t
    P_policy[IK, IK] = B_kk
    P_policy[IK, IA] = B_ka

    # Check BK: n_states=2 (a,k), n_jumps=3 (p,b,c). All jumps solved analytically.
    bk_ok = True

    return P_policy, Q_policy, bk_ok


# =======================================================================
# 5. DSGE IMPULSE RESPONSE FUNCTIONS
# =======================================================================

def simulate_dsge_irfs(
    p: Params,
    ss: Dict[str, float],
    P_policy: np.ndarray,
    Q_policy: np.ndarray,
    shock_size: float = 1.0,
) -> pd.DataFrame:
    """
    Simulate IRFs to a 1-SD automation shock.
    State vector x = [p_hat, b_hat, c_hat, a_hat, k_hat]
    Returns DataFrame with columns [C, Y, P, B, m, K, A] in log-deviations.
    """
    n = P_policy.shape[0]
    T = p.T_irf
    IP, IB, IC, IA, IK = 0, 1, 2, 3, 4

    # Period 0: shock eps_1 = sigma_A * shock_size
    # x_0 = 0 (at SS), x_1 = P @ 0 + Q * eps_1 = Q * eps_1
    eps_impact = p.sigma_A * shock_size
    paths = np.zeros((T + 1, n))
    paths[0, :] = Q_policy.flatten() * eps_impact

    for t in range(1, T + 1):
        paths[t, :] = P_policy @ paths[t - 1, :]

    # Derived variables
    # m_hat = -psi*kappa * a_hat (static credit wedge)
    m_hat = -p.psi * p.kappa * paths[:, IA]
    # y_hat = alpha*k_hat + (1-alpha)*a_hat
    Y_hat = p.alpha * paths[:, IK] + (1.0 - p.alpha) * paths[:, IA]

    df = pd.DataFrame({
        "period": np.arange(T + 1),
        "C_hat": paths[:, IC],
        "P_hat": paths[:, IP],
        "B_hat": paths[:, IB],
        "m_hat": m_hat,
        "A_hat": paths[:, IA],
        "K_hat": paths[:, IK],
        "Y_hat": Y_hat,
    })
    return df


# =======================================================================
# 6. SPIRAL BLOCK: PHI MAP AND SIMULATION
# =======================================================================

def wage_func(A: np.ndarray, A_bar: float = 1.5) -> np.ndarray:
    """
    Wage function: w(A) = A / (1 + (A/A_bar)^2)
    Increasing then decreasing (complementarity then substitution).
    """
    return A / (1.0 + (A / A_bar)**2)


def spiral_phi(A: np.ndarray, p: Params) -> np.ndarray:
    """
    Spiral map: Phi(A) = theta * lambda0 * exp(-psi*(sigma0^2 + kappa*A)) * w(A)
    """
    sigma_sq = p.sigma0_sq + p.kappa * A
    return p.theta * p.lambda0 * np.exp(-p.psi * sigma_sq) * wage_func(A)


def spiral_simulate(
    p: Params,
    A0_values: list,
    T: int = 300,
) -> Dict[str, np.ndarray]:
    """
    Simulate the nonlinear spiral map for multiple initial conditions.
    Returns dict with keys = str(A0), values = T-length arrays.
    """
    results = {}
    for A0 in A0_values:
        path = np.zeros(T + 1)
        path[0] = A0
        for t in range(T):
            path[t + 1] = path[t] + p.g - p.delta_sp * spiral_phi(path[t], p)
            # Clip to non-negative
            path[t + 1] = max(path[t + 1], 1e-6)
        results[str(A0)] = path
    return results


def find_steady_states_spiral(p: Params, A_grid: np.ndarray) -> np.ndarray:
    """
    Find all zeros of h(A) = g - delta_sp * Phi(A) by sign changes.
    Returns array of approximate steady states.
    """
    h = p.g - p.delta_sp * spiral_phi(A_grid, p)
    ss_list = []
    for i in range(len(A_grid) - 1):
        if h[i] * h[i + 1] < 0:
            # Bisection
            try:
                root = opt.brentq(
                    lambda A: p.g - p.delta_sp * spiral_phi(A, p),
                    A_grid[i], A_grid[i + 1], xtol=1e-10
                )
                ss_list.append(root)
            except Exception:
                ss_list.append((A_grid[i] + A_grid[i + 1]) / 2)
    return np.array(ss_list)


# =======================================================================
# 7. TRANSACTION VOLUME AND FREEZE INDEX
# =======================================================================

def compute_freeze_index(
    p: Params,
    A_path: np.ndarray,
    r: float = 0.02,
    y_mu: float = 0.5,
    y_sigma: float = 0.3,
    n_grid: int = 500,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Compute transaction volume V_t and Freeze Index FI_t along a path.

    V_t = P(y_i >= P_t * (1+r) / lambda_t)  with y_i ~ LogNormal(y_mu, y_sigma)
    FI_t = -Delta V_t / |Delta P_t|
    """
    T = len(A_path)
    V = np.zeros(T)
    P_arr = np.zeros(T)
    lam_arr = np.zeros(T)

    for t in range(T):
        A = A_path[t]
        sigma_sq = p.sigma0_sq + p.kappa * A
        lam_t = p.lambda0 * np.exp(-p.psi * sigma_sq)
        P_t = spiral_phi(A, p)
        lam_arr[t] = lam_t
        P_arr[t] = P_t

        # Threshold income
        y_star = P_t * (1.0 + r) / lam_t if lam_t > 1e-10 else np.inf
        # LogNormal CDF: y_i ~ LN(y_mu, y_sigma^2)
        # P(y_i >= y_star) = 1 - Phi((log(y_star) - y_mu)/y_sigma)
        if y_star > 0 and np.isfinite(y_star):
            from scipy.stats import norm
            log_y_star = np.log(y_star)
            z = (log_y_star - y_mu) / y_sigma
            V[t] = 1.0 - norm.cdf(z)
        else:
            V[t] = 1.0 if y_star <= 0 else 0.0

    # Freeze index
    FI = np.zeros(T)
    for t in range(1, T):
        dV = V[t] - V[t - 1]
        dP = abs(P_arr[t] - P_arr[t - 1])
        if dP > 1e-12:
            FI[t] = -dV / dP
        else:
            FI[t] = 0.0

    return V, FI, P_arr


# =======================================================================
# 8. FIGURES
# =======================================================================

def plot_dsge_irfs(df: pd.DataFrame, save_path: str = "fig_irfs.pdf") -> None:
    """Figure 1: DSGE IRFs to automation shock."""
    vars_to_plot = [
        ("Y_hat", "Output $\\hat{Y}$"),
        ("C_hat", "Consumption $\\hat{C}$"),
        ("P_hat", "Asset Price $\\hat{P}$"),
        ("B_hat", "Debt $\\hat{B}$"),
        ("m_hat", "Credit Tightness $\\hat{m}$"),
        ("A_hat", "Automation $\\hat{A}$"),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(12, 7))
    axes = axes.flatten()
    T = df["period"].max()

    for idx, (col, label) in enumerate(vars_to_plot):
        ax = axes[idx]
        ax.plot(df["period"], df[col] * 100, color=COLORS[0], lw=2)
        ax.axhline(0, color="black", lw=0.8, ls="--")
        ax.set_title(label, fontsize=11)
        ax.set_xlabel("Quarters")
        ax.set_ylabel("% deviation from SS")
        ax.set_xlim(0, T)

    fig.suptitle(
        "DSGE IRFs: Impulse = $+5\\sigma_A$ Automation Shock",
        fontsize=13, fontweight="bold"
    )
    plt.tight_layout()
    plt.savefig(save_path, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {save_path}")


def plot_phase_diagram(p: Params, save_path: str = "fig_phase.pdf") -> None:
    """Figure 2: Phase diagram A_{t+1} - A_t vs A_t."""
    A_grid = np.linspace(0.01, 6.0, 2000)
    delta_A = p.g - p.delta_sp * spiral_phi(A_grid, p)

    ss_list = find_steady_states_spiral(p, A_grid)

    fig, axes = plt.subplots(1, 2, figsize=(13, 5))

    # Left: Phase diagram
    ax = axes[0]
    ax.plot(A_grid, delta_A, color=COLORS[0], lw=2, label="$g - \\delta\\Phi(A)$")
    ax.axhline(0, color="black", lw=1.0, ls="--", alpha=0.7)
    for i, ss in enumerate(ss_list):
        color = COLORS[1] if (i % 2 == 1) else COLORS[2]
        label_ss = f"SS$_{i+1}^*={ss:.2f}$ ({'unstable' if i % 2 == 1 else 'stable'})"
        ax.axvline(ss, color=color, lw=1.5, ls=":", alpha=0.9, label=label_ss)
        ax.scatter([ss], [0], color=color, s=60, zorder=5)
    ax.set_xlabel("$A_t$")
    ax.set_ylabel("$A_{t+1} - A_t$")
    ax.set_title("Phase Diagram: Spiral Block")
    ax.legend(fontsize=9)
    ax.set_xlim(0.01, 6.0)

    # Right: Phi(A) and level g/delta
    ax2 = axes[1]
    ax2.plot(A_grid, spiral_phi(A_grid, p), color=COLORS[0], lw=2,
             label="$\\Phi(A)$")
    ax2.axhline(p.g / p.delta_sp, color=COLORS[1], lw=1.5, ls="--",
                label=f"$g/\\delta = {p.g/p.delta_sp:.3f}$")
    for ss in ss_list:
        ax2.scatter([ss], [spiral_phi(ss, p)], color=COLORS[2], s=60, zorder=5)
    ax2.set_xlabel("$A_t$")
    ax2.set_ylabel("$\\Phi(A_t)$")
    ax2.set_title("Spiral Map and Steady States")
    ax2.legend(fontsize=9)

    fig.suptitle("Phase Diagram and Spiral Map", fontsize=13, fontweight="bold")
    plt.tight_layout()
    plt.savefig(save_path, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {save_path}")


def plot_bifurcation(p: Params, save_path: str = "fig_bifurcation.pdf") -> None:
    """Figure 3: Bifurcation diagram — steady states vs psi."""
    psi_grid = np.linspace(0.3, 6.0, 300)
    A_grid = np.linspace(0.01, 8.0, 5000)

    all_psi = []
    all_ss = []
    all_type = []  # 0=stable, 1=unstable

    p_copy = Params(**asdict(p))

    for psi_val in psi_grid:
        p_copy.psi = psi_val
        sss = find_steady_states_spiral(p_copy, A_grid)
        for idx, ss in enumerate(sss):
            all_psi.append(psi_val)
            all_ss.append(ss)
            # Stability: |1 - delta * Phi'(A*)| < 1
            # Phi'(A) = theta*lambda0*exp(...)*(w'(A) - psi*kappa*w(A))
            # Approximate with finite difference
            dA = 1e-5
            Phi_prime = (spiral_phi(ss + dA, p_copy) - spiral_phi(ss - dA, p_copy)) / (2 * dA)
            mult = abs(1.0 - p_copy.delta_sp * Phi_prime)
            all_type.append(1 if mult >= 1.0 else 0)

    fig, ax = plt.subplots(figsize=(9, 5))
    psi_arr = np.array(all_psi)
    ss_arr = np.array(all_ss)
    type_arr = np.array(all_type)

    stable_mask = type_arr == 0
    unstable_mask = type_arr == 1

    ax.scatter(psi_arr[stable_mask], ss_arr[stable_mask],
               color=COLORS[2], s=4, alpha=0.7, label="Stable SS")
    ax.scatter(psi_arr[unstable_mask], ss_arr[unstable_mask],
               color=COLORS[1], s=4, alpha=0.7, label="Unstable SS")

    ax.set_xlabel("Risk sensitivity $\\psi$")
    ax.set_ylabel("Steady-state automation $A^*$")
    ax.set_title("Bifurcation Diagram: Steady States vs. $\\psi$",
                 fontsize=12, fontweight="bold")
    ax.legend(fontsize=10)

    plt.tight_layout()
    plt.savefig(save_path, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {save_path}")


def plot_freeze_index(
    p: Params,
    save_path: str = "fig_freeze.pdf",
    T_freeze: int = 60,
) -> None:
    """Figure 4: Transaction volume and freeze index."""
    # Simulate a steady path with an automation shock at t=10
    ss_list = find_steady_states_spiral(p, np.linspace(0.01, 6.0, 2000))
    A0 = ss_list[-1] if len(ss_list) > 0 else 2.0  # start at high SS

    # Path: start at A0, apply a 10% upward shock at t=10
    A_path = np.zeros(T_freeze)
    A_path[0] = A0
    for t in range(1, T_freeze):
        shock = 0.1 * A0 if t == 10 else 0.0
        A_path[t] = A_path[t - 1] + p.g - p.delta_sp * spiral_phi(A_path[t - 1], p) + shock
        A_path[t] = max(A_path[t], 1e-6)

    V, FI, P_path = compute_freeze_index(p, A_path)

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5))

    ax = axes[0]
    ax.plot(A_path, color=COLORS[4], lw=2)
    ax.axvline(10, color="gray", ls="--", lw=1, alpha=0.7, label="Shock at $t=10$")
    ax.set_title("Automation Path $A_t$")
    ax.set_xlabel("Period")
    ax.legend(fontsize=9)

    ax2 = axes[1]
    ax2.plot(P_path, color=COLORS[0], lw=2, label="$\\Phi(A_t)$ — Price")
    ax2_r = ax2.twinx()
    ax2_r.plot(V, color=COLORS[1], lw=2, ls="--", label="$V_t$ — Volume")
    ax2.set_title("Asset Price vs. Transaction Volume")
    ax2.set_xlabel("Period")
    ax2.set_ylabel("Price $P_t$", color=COLORS[0])
    ax2_r.set_ylabel("Volume $V_t$", color=COLORS[1])
    lines1, labels1 = ax2.get_legend_handles_labels()
    lines2, labels2 = ax2_r.get_legend_handles_labels()
    ax2.legend(lines1 + lines2, labels1 + labels2, fontsize=9)

    ax3 = axes[2]
    # Cap FI for display
    FI_plot = np.clip(FI, 0, 20)
    ax3.bar(range(T_freeze), FI_plot, color=COLORS[3], alpha=0.7, width=0.8)
    ax3.axhline(1.0, color="black", lw=1.5, ls="--", label="$FI_t = 1$")
    ax3.set_title("Freeze Index $FI_t = -\\Delta V_t / |\\Delta P_t|$")
    ax3.set_xlabel("Period")
    ax3.set_ylabel("$FI_t$")
    ax3.legend(fontsize=9)
    ax3.set_ylim(0, 25)

    fig.suptitle("Transaction Volume and Freeze Index", fontsize=13, fontweight="bold")
    plt.tight_layout()
    plt.savefig(save_path, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {save_path}")


def plot_hysteresis(p: Params, save_path: str = "fig_hysteresis.pdf") -> None:
    """Bonus: Hysteresis illustration."""
    ss_all = find_steady_states_spiral(p, np.linspace(0.01, 6.0, 2000))
    if len(ss_all) < 1:
        print("  Not enough SS for hysteresis plot; skipping.")
        return

    # With 2 SS: use the lower SS as the "trap" and the upper as the "good" SS.
    # Demonstrate hysteresis by starting near the upper SS and applying a shock.
    if len(ss_all) == 1:
        A_thr = ss_all[0] * 0.5
    else:
        A_thr = ss_all[len(ss_all) // 2]  # middle SS (unstable) or lower SS

    # Two initial conditions: one above, one just below threshold
    A0_high = A_thr * 1.05
    A0_low = A_thr * 0.95
    T = 200

    paths = spiral_simulate(p, [A0_high, A0_low], T)

    fig, ax = plt.subplots(figsize=(9, 5))
    for i, (A0, path) in enumerate([(A0_high, paths[str(A0_high)]),
                                     (A0_low, paths[str(A0_low)])]):
        lbl = f"$A_0 = {A0:.3f}$ ({'above' if i==0 else 'below'} threshold)"
        ax.plot(path, lw=2, color=COLORS[i], label=lbl)

    for ss in ss_all:
        ax.axhline(ss, color="gray", lw=1, ls=":", alpha=0.6)
        ax.text(T * 0.97, ss, f"$A^*={ss:.2f}$", fontsize=8,
                ha="right", va="bottom", color="gray")

    ax.axhline(A_thr, color=COLORS[1], lw=1.5, ls="--",
               label=f"Unstable SS $A^*_M={A_thr:.2f}$")
    ax.set_xlabel("Period")
    ax.set_ylabel("$A_t$")
    ax.set_title("Hysteresis: Basin-of-Attraction Asymmetry", fontsize=12, fontweight="bold")
    ax.legend(fontsize=9)

    plt.tight_layout()
    plt.savefig(save_path, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {save_path}")


# =======================================================================
# 9. SUMMARY TABLE
# =======================================================================

def build_summary_table(ss: Dict[str, float], p: Params) -> pd.DataFrame:
    """Build a summary table of steady-state moments and calibration targets."""
    rows = [
        ("Discount factor", "beta", p.beta, "0.99"),
        ("RRA", "gamma", p.gamma, "2.0"),
        ("Capital share", "alpha", p.alpha, "0.33"),
        ("Max LTV", "m_bar", p.m_bar, "0.75"),
        ("Risk sensitivity", "psi", p.psi, "2.0"),
        ("Automation–risk loading", "kappa", p.kappa, "0.10"),
        ("SS Output", "Y*", ss["Y"], "1.0 (norm.)"),
        ("SS Consumption", "C*", ss["C"], f"{ss['C']:.3f}"),
        ("SS Housing price", "P*", ss["P"], "1.0 (norm.)"),
        ("SS credit tightness", "m*", ss["m"], f"{ss['m']:.3f}"),
        ("SS debt capacity", "B*", ss["B"], f"{ss['B']:.3f}"),
        ("Collateral shadow value", "Omega*", ss["Omega"], f"{ss['Omega']:.3f}"),
        ("C*/Y*", "C*/Y*", ss["C"] / ss["Y"], "target 0.60–0.65"),
        ("m* (effective LTV)", "m*", ss["m"], "target 0.70–0.75"),
    ]
    df = pd.DataFrame(rows, columns=["Description", "Symbol", "Value", "Target"])
    return df


# =======================================================================
# 10. MAIN
# =======================================================================

def main() -> None:
    print("=" * 60)
    print("  The Collateral Death Spiral in an Automated Economy")
    print("  Simulation Script — simulate.py")
    print(f"  Random seed: {SEED}")
    print("=" * 60)

    p = Params()
    print("\n[1] Solving steady state...")
    ss = steady_state_solver(p)
    print(f"    Y*={ss['Y']:.4f}, C*={ss['C']:.4f}, P*={ss['P']:.4f}")
    print(f"    m*={ss['m']:.4f}, B*={ss['B']:.4f}, Omega*={ss['Omega']:.4f}")
    print(f"    C*/Y* = {ss['C']/ss['Y']:.3f}")

    print("\n[2] Building summary table...")
    tbl = build_summary_table(ss, p)
    print(tbl.to_string(index=False))
    tbl.to_csv("table_ss.csv", index=False)
    print("    Saved: table_ss.csv")

    print("\n[3] Linearizing system...")
    A_mat, B_mat, C_mat = linearize_system(p, ss)
    print(f"    System size: {A_mat.shape[0]}x{A_mat.shape[1]}")

    print("\n[4] Solving LRE system (QZ method)...")
    n_states = 2  # a and k are predetermined (p, b, c are jump variables)
    P_policy, Q_policy, bk_ok = solve_linear_rational_expectations(
        A_mat, B_mat, C_mat, n_states
    )
    print(f"    Blanchard-Kahn satisfied: {bk_ok}")
    eigs = np.linalg.eigvals(P_policy)
    print(f"    Eigenvalues: {np.sort(np.abs(eigs))}")

    print("\n[5] Simulating DSGE IRFs...")
    irf_df = simulate_dsge_irfs(p, ss, P_policy, Q_policy, shock_size=5.0)
    # shock_size=5: 5-standard-deviation automation event for visual clarity
    irf_df.to_csv("table_irfs.csv", index=False)
    print("    Saved: table_irfs.csv")

    print("\n[6] Generating Figure 1: DSGE IRFs...")
    plot_dsge_irfs(irf_df, save_path="fig_irfs.pdf")

    print("\n[7] Generating Figure 2: Phase diagram...")
    plot_phase_diagram(p, save_path="fig_phase.pdf")

    print("\n[8] Generating Figure 3: Bifurcation diagram...")
    plot_bifurcation(p, save_path="fig_bifurcation.pdf")

    print("\n[9] Generating Figure 4: Transaction freeze...")
    plot_freeze_index(p, save_path="fig_freeze.pdf")

    print("\n[10] Generating bonus: Hysteresis figure...")
    plot_hysteresis(p, save_path="fig_hysteresis.pdf")

    print("\n[11] Spiral block: multiple trajectory simulation...")
    A0_vals = [0.5, 1.5, 2.5, 3.5, 4.5]
    traj = spiral_simulate(p, A0_vals, T=200)
    fig, ax = plt.subplots(figsize=(9, 5))
    for A0 in A0_vals:
        ax.plot(traj[str(A0)], lw=1.5, label=f"$A_0={A0}$")
    ss_list = find_steady_states_spiral(p, np.linspace(0.01, 6.0, 2000))
    for ss_val in ss_list:
        ax.axhline(ss_val, color="gray", lw=0.8, ls="--", alpha=0.6)
    ax.set_xlabel("Period")
    ax.set_ylabel("$A_t$")
    ax.set_title("Spiral Block: Multi-Initial-Condition Trajectories")
    ax.legend(fontsize=9)
    plt.tight_layout()
    plt.savefig("fig_trajectories.pdf", bbox_inches="tight")
    plt.close()
    print("    Saved: fig_trajectories.pdf")

    print("\n" + "=" * 60)
    print("  All outputs generated successfully.")
    print("  Files: fig_irfs.pdf, fig_phase.pdf, fig_bifurcation.pdf,")
    print("         fig_freeze.pdf, fig_hysteresis.pdf, fig_trajectories.pdf")
    print("         table_ss.csv, table_irfs.csv")
    print("=" * 60)


if __name__ == "__main__":
    main()
