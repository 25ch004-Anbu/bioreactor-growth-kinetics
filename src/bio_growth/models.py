"""Monod, Haldane, chemostat washout, and fed-batch bioreactor ODE solvers."""

from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp


def mu_monod(s: float, mu_max: float, ks: float) -> float:
    """Monod specific growth rate (1/h)."""
    s_pos = max(s, 0.0)
    return mu_max * s_pos / (ks + s_pos)


def mu_haldane(s: float, mu_max: float, ks: float, ki: float) -> float:
    """Haldane substrate-inhibition specific growth rate (1/h)."""
    s_pos = max(s, 0.0)
    return mu_max * s_pos / (ks + s_pos + (s_pos**2) / ki)


def simulate_batch(
    t_eval: np.ndarray,
    x0: float,
    s0: float,
    mu_max: float,
    ks: float,
    y_xs: float,
    alpha: float = 0.2,
    beta: float = 0.02,
    ki: float | None = None,
) -> dict[str, np.ndarray]:
    """Simulate batch bioreactor with optional Haldane inhibition and Luedeking-Piret product."""

    def rhs(_t: float, y: np.ndarray) -> np.ndarray:
        x, s, _p = max(y[0], 0.0), max(y[1], 0.0), max(y[2], 0.0)
        mu = mu_monod(s, mu_max, ks) if ki is None else mu_haldane(s, mu_max, ks, ki)
        dx = mu * x
        ds = -(mu / y_xs) * x
        dp = (alpha * mu + beta) * x
        return np.array([dx, ds, dp])

    sol = solve_ivp(rhs, (float(t_eval[0]), float(t_eval[-1])), [x0, s0, 0.0], t_eval=t_eval, rtol=1e-9, atol=1e-11)
    if not sol.success:
        raise RuntimeError(sol.message)
    return {"t": t_eval, "X": sol.y[0], "S": np.maximum(sol.y[1], 0.0), "P": sol.y[2]}


def simulate_fed_batch(
    t_eval: np.ndarray,
    v0: float,
    x0: float,
    s0: float,
    s_in: float,
    feed_rate: float,
    mu_max: float,
    ks: float,
    y_xs: float,
    v_max: float,
) -> dict[str, np.ndarray]:
    """Simulate constant-feed fed-batch bioreactor stopping feed at v_max."""

    def rhs(_t: float, y: np.ndarray) -> np.ndarray:
        v, vx, vs = y[0], max(y[1], 0.0), max(y[2], 0.0)
        f = feed_rate if v < v_max else 0.0
        s = vs / v
        mu = mu_monod(s, mu_max, ks)
        return np.array([f, mu * vx, f * s_in - (mu / y_xs) * vx])

    sol = solve_ivp(rhs, (float(t_eval[0]), float(t_eval[-1])), [v0, v0 * x0, v0 * s0], t_eval=t_eval, rtol=1e-8, atol=1e-10)
    if not sol.success:
        raise RuntimeError(sol.message)
    v = sol.y[0]
    return {"t": t_eval, "V": v, "X": sol.y[1] / v, "S": np.maximum(sol.y[2] / v, 0.0)}


def chemostat_curve(d_vals: np.ndarray, s_in: float, mu_max: float, ks: float, y_xs: float) -> dict[str, np.ndarray]:
    """Compute steady-state Monod chemostat X, S, and volumetric biomass productivity D*X."""
    d_wash = mu_monod(s_in, mu_max, ks)
    s_ss = np.where(d_vals < d_wash, ks * d_vals / np.maximum(mu_max - d_vals, 1e-12), s_in)
    x_ss = np.maximum(y_xs * (s_in - s_ss), 0.0)
    d_opt = mu_max * (1.0 - np.sqrt(ks / (ks + s_in)))
    return {"D": d_vals, "X": x_ss, "S": s_ss, "DX": d_vals * x_ss, "D_washout": np.array([d_wash]), "D_opt": np.array([d_opt])}
