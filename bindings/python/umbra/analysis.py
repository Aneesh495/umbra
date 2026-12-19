"""
umbra: Post-processing and scientific error analysis
Computes L1, L2, L_inf error norms and convergence rates across spatial grid refinements.
"""

import numpy as np
from typing import Dict, Any, List

def compute_error_norms(numerical: np.ndarray, exact: np.ndarray) -> Dict[str, float]:
    """
    Computes discrete L1, L2, and L_infinity relative error norms between numerical and exact fields.
    """
    if numerical.shape != exact.shape:
        raise ValueError("numerical and exact fields must have the same shape")
    if numerical.size == 0:
        raise ValueError("numerical and exact fields must be nonempty")
    # Promote before subtraction or squaring: same-dtype integer arithmetic
    # can wrap even though the final normalized result is a float.
    dtype = np.result_type(numerical.dtype, exact.dtype, np.float64)
    exact = exact.astype(dtype, copy=False)
    diff = numerical.astype(dtype, copy=False) - exact
    norm_exact_l1 = float(np.sum(np.abs(exact))) + 1.0e-14
    norm_exact_l2 = float(np.sqrt(np.sum(np.abs(exact)**2))) + 1.0e-14
    norm_exact_linf = float(np.max(np.abs(exact))) + 1.0e-14

    l1 = float(np.sum(np.abs(diff))) / norm_exact_l1
    l2 = float(np.sqrt(np.sum(np.abs(diff)**2))) / norm_exact_l2
    linf = float(np.max(np.abs(diff))) / norm_exact_linf

    return {
        "l1": l1,
        "l2": l2,
        "linf": linf,
        "max_abs": float(np.max(np.abs(diff))),
    }

def compute_convergence_rate(resolutions: List[int], errors: List[float]) -> float:
    """
    Estimate convergence order in log-log space from positive finite samples.

    Return 0.0 for fewer than two valid paired samples. Zero errors and
    indistinguishable resolution levels cannot define a logarithmic slope.
    """
    n_grid = np.asarray(resolutions, dtype=float)
    err = np.asarray(errors, dtype=float)
    if n_grid.ndim != 1 or err.ndim != 1 or n_grid.shape != err.shape:
        raise ValueError("resolutions and errors must be paired one-dimensional samples")
    if not np.all(np.isfinite(n_grid) & (n_grid > 0)):
        raise ValueError("convergence rate requires positive finite resolutions")
    if not np.all(np.isfinite(err) & (err > 0)):
        raise ValueError("convergence rate requires positive finite errors")
    if n_grid.size < 2:
        return 0.0

    log_n = np.log(n_grid)
    if np.all(log_n == log_n[0]):
        raise ValueError("convergence rate requires at least two distinct resolutions")
    log_e = np.log(err)

    # Slope of log(error) vs log(N)
    poly = np.polyfit(log_n, log_e, 1)
    rate = -poly[0] # Order of accuracy is negative of slope
    return float(rate)
