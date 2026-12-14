"""Lab-convention ECM fits and conditional residual bootstrap.

Parameter order: Rs, R1, C1, gamma1, C2, gamma2. CPE exponent = 1-gamma.
v1 follows the supplied MATLAB initialization, sine bounds transform and cost.
v2 is a separately labelled robustness analysis using relative complex error.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq, least_squares, minimize

PARAMETERS = ("Rs", "R1", "C1", "gamma1", "C2", "gamma2")
POSITIVE = np.array([0, 1, 2, 4])
V2_LOWER_PHYSICAL = np.array([1e-6, 1e-6, 1., 0., 1., 0.])
V2_UPPER_PHYSICAL = np.array([.01, .01, 100000., .99, 100000., .99])
V1_LOWER = np.zeros(3)
V1_UPPER = np.array([3500., 1., 3500.])


def impedance(omega, parameters):
    Rs, R1, C1, gamma1, C2, gamma2 = np.asarray(parameters, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        return Rs + R1 / (1 + R1 * C1 * (1j * omega) ** (1 - gamma1)) + 1 / (C2 * (1j * omega) ** (1 - gamma2))


def characteristic_frequency(parameters):
    _, R1, C1, gamma1, _, _ = parameters
    if R1 <= 0 or C1 <= 0 or gamma1 >= 1:
        return np.nan
    return float(np.exp(-np.log(2 * np.pi) - np.log(R1 * C1) / (1 - gamma1)))


def fit_metrics(omega, measured, parameters):
    fitted = impedance(omega, parameters)
    capacitance = -1 / (omega * measured.imag)
    fitted_capacitance = -1 / (omega * fitted.imag)
    relative = abs(measured - fitted) / abs(measured)
    return {"err_real": float(np.mean(abs(measured.real - fitted.real) / measured.real) * 100),
            "err_C": float(np.mean(abs(capacitance - fitted_capacitance) / capacitance) * 100),
            "mean_relative_complex_error_pct": float(np.mean(relative) * 100),
            "relative_complex_RMSE_pct": float(np.sqrt(np.mean(relative ** 2)) * 100),
            "f1": characteristic_frequency(parameters)}


def _bounded_start(initial, lower=V1_LOWER, upper=V1_UPPER):
    unconstrained = np.empty_like(initial, dtype=float)
    for i, value in enumerate(initial):
        if value <= lower[i]:
            unconstrained[i] = -np.pi / 2
        elif value >= upper[i]:
            unconstrained[i] = np.pi / 2
        else:
            unit = 2 * (value - lower[i]) / (upper[i] - lower[i]) - 1
            unconstrained[i] = 2 * np.pi + np.arcsin(np.clip(unit, -1, 1))
    return unconstrained


def _bounded_physical(unconstrained, lower=V1_LOWER, upper=V1_UPPER):
    values = lower + (np.sin(unconstrained) + 1) / 2 * (upper - lower)
    return np.clip(values, lower, upper)


def fit_v1(omega, measured):
    """Port the supplied model_CPERCPE2.m without target-curve edits."""
    frequency = np.asarray(omega) / (2 * np.pi)
    measured = np.asarray(measured, dtype=complex)
    Rs = float(measured[0].real)
    denominator = measured[-1].real - measured[-2].real
    if denominator == 0:
        raise ValueError("Zero real-impedance difference in low-frequency slope")
    slope = (-measured[-1].imag + measured[-2].imag) / denominator
    if slope == 0:
        raise ValueError("Zero low-frequency Nyquist slope")
    gamma2 = float(2 / np.pi * np.arctan(1 / slope))
    C2_initial = float(-1 / (measured[-1].imag * omega[-1] ** (1 - gamma2)))
    residual = measured - Rs - 1 / (C2_initial * (1j * omega) ** (1 - gamma2))
    R1 = float(residual[-1].real)
    if R1 <= 0 or C2_initial <= 0 or not 0 <= gamma2 < 1:
        raise ValueError("Invalid fixed-parameter initialization")
    candidates = np.flatnonzero(residual.real > R1 / 2)
    if not len(candidates) or candidates[0] == 0:
        raise ValueError("No valid two-point bracket for the arc apex")
    i = int(candidates[0])
    fraction = (R1 / 2 - residual[i - 1].real) / (residual[i].real - residual[i - 1].real)
    f_apex = float(frequency[i - 1] + fraction * (frequency[i] - frequency[i - 1]))
    h = float(-residual[i - 1].imag + fraction * (-residual[i].imag + residual[i - 1].imag))
    if f_apex <= 0 or h <= 0:
        raise ValueError("Nonpositive apex frequency/height")
    equation = lambda alpha: R1 / 2 * np.sin(alpha * np.pi / 2) - h * np.cos(alpha * np.pi / 2) - h
    alpha = brentq(equation, 1e-12, 1 - 1e-12, xtol=1e-14)
    gamma1_initial = float(1 - alpha)
    C1_initial = float(1 / (R1 * (2 * np.pi * f_apex) ** alpha))
    initial = np.array([C1_initial, gamma1_initial, C2_initial])

    def objective(unconstrained):
        C1, gamma1, C2 = _bounded_physical(unconstrained)
        if C2 == 0:
            return np.inf
        model = impedance(omega[1:], [Rs, R1, C1, gamma1, C2, gamma2])
        difference = measured[1:] - model
        return float(np.sqrt(np.sum(difference.real ** 2 + difference.imag ** 2)))

    result = minimize(objective, _bounded_start(initial), method="Nelder-Mead",
                      options={"xatol": 1e-4, "fatol": 1e-4, "maxiter": 100000,
                               "maxfev": 100000, "adaptive": False})
    C1, gamma1, C2 = _bounded_physical(result.x)
    parameters = np.array([Rs, R1, C1, gamma1, C2, gamma2])
    flags = []
    if not result.success:
        flags.append("v1_optimizer_not_converged")
    for name, value, upper in zip(("C1", "gamma1", "C2"), (C1, gamma1, C2), V1_UPPER):
        if value <= 1e-6 * max(1, upper):
            flags.append(f"{name}_lower_bound")
        if upper - value <= 1e-6 * max(1, upper):
            flags.append(f"{name}_upper_bound")
    return {"parameters": parameters, "success": bool(result.success), "status": int(result.status),
            "message": str(result.message), "nfev": int(result.nfev), "iterations": int(result.nit),
            "objective_Ohm": float(result.fun), "initial_C1": C1_initial,
            "initial_gamma1": gamma1_initial, "initial_C2": C2_initial,
            "initial_f_apex_Hz": f_apex, "initial_arc_height_Ohm": h,
            "flags": flags, **fit_metrics(omega, measured, parameters)}


def to_internal(parameters):
    internal = np.asarray(parameters, dtype=float).copy()
    internal[POSITIVE] = np.log(internal[POSITIVE])
    return internal


def to_physical(internal):
    physical = np.asarray(internal, dtype=float).copy()
    physical[POSITIVE] = np.exp(physical[POSITIVE])
    return physical


V2_LOWER = to_internal(V2_LOWER_PHYSICAL)
V2_UPPER = to_internal(V2_UPPER_PHYSICAL)


def model_and_jacobian(omega, internal):
    """Analytic Jacobian in log-positive/raw-gamma coordinates."""
    Rs, R1, C1, gamma1, C2, gamma2 = to_physical(internal)
    log_jomega = np.log(1j * omega)
    s = R1 * C1 * np.exp((1 - gamma1) * log_jomega)
    storage = np.exp(-(1 - gamma2) * log_jomega) / C2
    model = Rs + R1 / (1 + s) + storage
    jacobian = np.column_stack([
        np.full(len(omega), Rs), R1 / (1 + s) ** 2,
        -R1 * s / (1 + s) ** 2,
        R1 * s * log_jomega / (1 + s) ** 2,
        -storage, storage * log_jomega])
    return model, jacobian


def solve_v2(omega, measured, start, scale=None, max_nfev=3000):
    scale = abs(measured) if scale is None else np.asarray(scale)
    start = np.clip(start, V2_LOWER + 1e-10, V2_UPPER - 1e-10)

    def residual(x):
        model, _ = model_and_jacobian(omega, x)
        delta = (model - measured) / scale
        return np.r_[delta.real, delta.imag]

    def jacobian(x):
        _, jac = model_and_jacobian(omega, x)
        jac = jac / scale[:, None]
        return np.vstack([jac.real, jac.imag])

    return least_squares(residual, start, jac=jacobian, bounds=(V2_LOWER, V2_UPPER),
                         method="trf", loss="linear", x_scale="jac", ftol=1e-10,
                         xtol=1e-10, gtol=1e-10, max_nfev=max_nfev)


def fit_v2(omega, measured, reference, seed, n_starts=5):
    initial = np.clip(reference, V2_LOWER_PHYSICAL + 1e-9,
                      V2_UPPER_PHYSICAL - 1e-9)
    base = to_internal(initial)
    rng = np.random.default_rng(seed)
    results = []
    for i in range(n_starts):
        perturbation = np.zeros(6) if i == 0 else rng.normal(0, [.4, .5, .5, .1, .3, .06])
        results.append(solve_v2(omega, measured, base + perturbation))
    best = min(results, key=lambda result: float(result.cost))
    parameters = to_physical(best.x)
    flags = []
    if not best.success:
        flags.append("v2_optimizer_not_converged")
    for i, name in enumerate(PARAMETERS):
        if best.active_mask[i] != 0 or min(best.x[i] - V2_LOWER[i], V2_UPPER[i] - best.x[i]) <= 1e-6:
            flags.append(f"{name}_v2_bound")
    singular = np.linalg.svd(best.jac, compute_uv=False)
    condition = float(singular[0] / singular[-1]) if singular[-1] > 0 else np.inf
    if condition > 1e6:
        flags.append("ill_conditioned_scaled_jacobian")
    near_best = [r for r in results if r.cost <= best.cost * (1 + 1e-6) + 1e-14]
    tied = np.array([to_physical(r.x) for r in near_best])
    spread = np.ptp(tied, axis=0) / np.maximum(parameters, 1e-15) * 100
    return {"parameters": parameters, "internal": best.x, "success": bool(best.success),
            "status": int(best.status), "message": str(best.message), "nfev": int(best.nfev),
            "objective_weighted_SSE": float(2 * best.cost), "n_starts": n_starts,
            "converged_starts": sum(bool(r.success) for r in results),
            "scaled_jacobian_condition": condition, "near_best_start_count": len(near_best),
            "near_best_start_max_parameter_spread_pct": float(spread.max()), "flags": flags,
            "start_log": [{"start_index": i, "success": bool(r.success), "status": int(r.status),
                           "cost_weighted_SSE": float(2 * r.cost), "nfev": int(r.nfev),
                           **dict(zip(PARAMETERS, to_physical(r.x)))} for i, r in enumerate(results)],
            **fit_metrics(omega, measured, parameters)}


def bootstrap_v2(omega, measured, fit, seed, n_bootstrap=200, n_starts=2):
    """Paired complex standardized residual resampling, conditional on v2.

    Scale = |measured Z| is held fixed; centered real/imag residual pairs are
    resampled together. The variance correction uses 2*N-6 residual degrees
    of freedom. This models proportional measurement error, not repeatability
    or misspecification. Every replicate's status and bounds are returned.
    """
    rng = np.random.default_rng(seed)
    scale = abs(measured)
    fitted = impedance(omega, fit["parameters"])
    residual = (measured - fitted) / scale
    residual = (residual - residual.mean()) * np.sqrt(2 * len(omega) / (2 * len(omega) - 6))
    samples = np.full((n_bootstrap, 6), np.nan)
    statuses, bounds, nfev = np.zeros(n_bootstrap, dtype=int), np.zeros((n_bootstrap, 6), dtype=int), np.zeros(n_bootstrap, dtype=int)
    for i in range(n_bootstrap):
        observed = fitted + scale * residual[rng.integers(0, len(omega), len(omega))]
        candidates = []
        for start_index in range(n_starts):
            perturbation = np.zeros(6) if start_index == 0 else rng.normal(0, [.15, .25, .25, .04, .15, .025])
            candidates.append(solve_v2(omega, observed, fit["internal"] + perturbation, scale=scale))
        best = min(candidates, key=lambda result: float(result.cost))
        statuses[i], bounds[i], nfev[i] = best.status, best.active_mask, best.nfev
        # Preserve nonconverged candidates separately in the status log;
        # they are missing in interval summaries, never silently successful.
        if best.success and np.isfinite(best.x).all():
            samples[i] = to_physical(best.x)
    return {"samples": samples, "status": statuses, "active_bounds": bounds, "nfev": nfev}
