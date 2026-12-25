"""
umbra: Post-processing and scientific error analysis
Computes L1, L2, L_inf error norms and convergence rates across spatial grid refinements.
"""

import math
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
    numerical = numerical.astype(dtype, copy=False)
    if not np.all(np.isfinite(exact)) or not np.all(np.isfinite(numerical)):
        raise ValueError("error norms require finite fields")
    with np.errstate(over="ignore", invalid="ignore"):
        reference = np.abs(exact)
        difference = np.abs(numerical - exact)
    if not np.all(np.isfinite(reference)) or not np.all(np.isfinite(difference)):
        raise ValueError("error norms require finite representable magnitudes")
    maximum = float(np.max(difference))
    # Give numerator and denominator independent scales. A common scale can
    # square a small but valid reference into zero even when their ratio fits.
    reference_scale = max(1.0e-14, float(np.max(reference)))
    if maximum == 0.0:
        return {"l1": 0.0, "l2": 0.0, "linf": 0.0, "max_abs": 0.0}
    with np.errstate(under="ignore"):
        ref = reference / reference_scale
        diff = difference / maximum
        epsilon = 1.0e-14 / reference_scale
        # Combine exponents after the normalized ratio: neither scale ratio
        # nor an unnormalized L1/L2 norm needs to be independently representable.
        dm, de = math.frexp(maximum)
        rm, re = math.frexp(reference_scale)

        def ratio(numerator, denominator):
            try:
                return math.ldexp((dm / rm) * (numerator / denominator), de - re)
            except OverflowError:
                return math.inf

        l1 = ratio(float(np.sum(diff)), float(np.sum(ref)) + epsilon)
        l2 = ratio(float(np.sqrt(np.sum(diff**2))), float(np.sqrt(np.sum(ref**2))) + epsilon)
        linf = ratio(float(np.max(diff)), float(np.max(ref)) + epsilon)

    return {
        "l1": l1,
        "l2": l2,
        "linf": linf,
        "max_abs": maximum,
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
