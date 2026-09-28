"""Coloc-style Bayesian colocalization posterior computation.

Data-free utilities operating on in-memory summary-statistic arrays:
per-variant effect-size estimates and standard errors for two traits over
the same set of variants. The approximate Bayes factor (ABF) construction
follows the summary-statistic colocalization approach of
Giambartolomei et al. (2014).

Hypotheses compared for one locus:

- H0: neither trait has a causal variant in the locus.
- H1: trait 1 only has a causal variant.
- H2: trait 2 only has a causal variant.
- H3: both traits have a causal variant, at two different variants.
- H4: both traits share a single causal variant.

All internal accumulation is in log space for numerical stability. No data
files are read; callers supply summary statistics from their own loaders.
The single-causal-variant-per-trait assumption and prior-sensitivity
caveats documented in ``docs/METHODS.md`` apply to every posterior
returned here.
"""

from __future__ import annotations

import math

import numpy as np

DEFAULT_P1 = 1e-4
"""Default prior probability that a variant is causal for trait 1 only."""

DEFAULT_P2 = 1e-4
"""Default prior probability that a variant is causal for trait 2 only."""

DEFAULT_P12 = 1e-5
"""Default prior probability that a variant is causal for both traits."""

DEFAULT_PRIOR_VAR = 0.15 ** 2
"""Default prior variance W of the per-variant effect size."""


def _as_finite_series(values, name):
    """Return ``values`` as a one-dimensional finite float array.

    Args:
        values: Array-like of per-variant numbers.
        name: Argument name used in error messages.

    Returns:
        A one-dimensional ``numpy.ndarray`` of dtype float.

    Raises:
        TypeError: If ``values`` is not array-like numeric.
        ValueError: If the array is not one-dimensional, is empty, or
            contains non-finite values.
    """
    try:
        arr = np.asarray(values, dtype=float)
    except (TypeError, ValueError) as exc:
        raise TypeError(f"{name} must be array-like numeric, got {type(values).__name__}") from exc
    if arr.ndim != 1:
        raise ValueError(f"{name} must be one-dimensional, got shape {arr.shape}")
    if arr.size == 0:
        raise ValueError(f"{name} must contain at least one variant")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} must contain only finite values")
    return arr


def _logsumexp(log_values):
    """Stable log(sum(exp(log_values))) over a one-dimensional array."""
    arr = np.asarray(log_values, dtype=float)
    peak = np.max(arr)
    if not np.isfinite(peak):
        return peak
    return float(peak + np.log(np.sum(np.exp(arr - peak))))


def _log_difference(log_a, log_b):
    """Return log(exp(log_a) - exp(log_b)) for log_a >= log_b.

    Returns ``-inf`` when the difference is zero (or, through floating
    point accumulation, marginally negative), which corresponds to a
    zero-weight hypothesis.
    """
    if log_b == -math.inf:
        return float(log_a)
    gap = log_b - log_a
    if gap >= 0.0:
        return -math.inf
    return float(log_a + np.log1p(-np.exp(gap)))


def log_approximate_bayes_factors(beta, se, prior_var=DEFAULT_PRIOR_VAR):
    """Per-variant log approximate Bayes factors of association.

    For variant i with effect estimate beta_i and standard error se_i, the
    ABF of a nonzero-effect model against the null is

    ``ABF_i = sqrt(1 - r_i) * exp(0.5 * z_i**2 * r_i)`` with
    ``r_i = W / (V_i + W)``, ``V_i = se_i**2``, ``z_i = beta_i / se_i``,
    and prior variance ``W = prior_var``.

    Args:
        beta: Per-variant effect-size estimates.
        se: Per-variant standard errors; every entry must be positive.
        prior_var: Prior variance W of the effect size. Must be positive.

    Returns:
        A one-dimensional ``numpy.ndarray`` of log ABF values, one per
        variant.

    Raises:
        ValueError: On shape mismatch, empty input, non-finite values,
            non-positive standard errors, or non-positive ``prior_var``.
        TypeError: On non-numeric input.
    """
    beta_arr = _as_finite_series(beta, "beta")
    se_arr = _as_finite_series(se, "se")
    if beta_arr.shape != se_arr.shape:
        raise ValueError(
            f"beta and se must have identical shape, got {beta_arr.shape} and {se_arr.shape}"
        )
    if np.any(se_arr <= 0.0):
        raise ValueError("se entries must be strictly positive")
    if not np.isfinite(prior_var) or prior_var <= 0.0:
        raise ValueError(f"prior_var must be a positive finite number, got {prior_var!r}")
    variance = se_arr ** 2
    shrink = prior_var / (variance + prior_var)
    z_squared = (beta_arr / se_arr) ** 2
    return 0.5 * np.log1p(-shrink) + 0.5 * z_squared * shrink


def coloc_posteriors(
    beta1,
    se1,
    beta2,
    se2,
    p1=DEFAULT_P1,
    p2=DEFAULT_P2,
    p12=DEFAULT_P12,
    prior_var1=DEFAULT_PRIOR_VAR,
    prior_var2=DEFAULT_PRIOR_VAR,
):
    """Posterior probabilities of colocalization hypotheses H0-H4.

    Both traits must be summarized over the same variant set (variant i in
    trait 1 is the same variant as variant i in trait 2), as required by
    the summary-statistic colocalization model.

    Args:
        beta1: Per-variant effect estimates for trait 1.
        se1: Per-variant standard errors for trait 1 (strictly positive).
        beta2: Per-variant effect estimates for trait 2.
        se2: Per-variant standard errors for trait 2 (strictly positive).
        p1: Prior probability a variant is causal for trait 1 only.
        p2: Prior probability a variant is causal for trait 2 only.
        p12: Prior probability a variant is causal for both traits.
        prior_var1: Effect-size prior variance W for trait 1.
        prior_var2: Effect-size prior variance W for trait 2.

    Returns:
        A dict with:

        - ``"PP0"`` ... ``"PP4"``: posterior probability of each
          hypothesis; the five values sum to one.
        - ``"log_weights"``: dict mapping ``"H0"`` ... ``"H4"`` to the
          unnormalized log weights, for diagnostics and sensitivity
          analyses.
        - ``"n_variants"``: number of variants in the locus.

    Raises:
        ValueError: On shape mismatch, empty input, non-finite values,
            non-positive standard errors, or invalid priors.
        TypeError: On non-numeric summary statistics.
    """
    beta1_arr = _as_finite_series(beta1, "beta1")
    beta2_arr = _as_finite_series(beta2, "beta2")
    if beta1_arr.shape != beta2_arr.shape:
        raise ValueError(
            "trait 1 and trait 2 must share one variant set; "
            f"got {beta1_arr.size} and {beta2_arr.size} variants"
        )
    for prior_name, prior_value in (("p1", p1), ("p2", p2), ("p12", p12)):
        if not np.isfinite(prior_value) or prior_value <= 0.0:
            raise ValueError(f"{prior_name} must be a positive finite number, got {prior_value!r}")

    labf1 = log_approximate_bayes_factors(beta1_arr, se1, prior_var=prior_var1)
    labf2 = log_approximate_bayes_factors(beta2_arr, se2, prior_var=prior_var2)

    log_s1 = _logsumexp(labf1)
    log_s2 = _logsumexp(labf2)
    log_shared = _logsumexp(labf1 + labf2)
    # Sum over ordered pairs of distinct variants equals S1*S2 minus the
    # shared-variant diagonal; a one-variant locus has zero H3 weight.
    log_distinct = _log_difference(log_s1 + log_s2, log_shared)

    log_weights = {
        "H0": 0.0,
        "H1": math.log(p1) + log_s1,
        "H2": math.log(p2) + log_s2,
        "H3": math.log(p1) + math.log(p2) + log_distinct,
        "H4": math.log(p12) + log_shared,
    }
    normalizer = _logsumexp(np.fromiter(log_weights.values(), dtype=float))
    posteriors = {name: float(np.exp(lw - normalizer)) for name, lw in log_weights.items()}

    return {
        "PP0": posteriors["H0"],
        "PP1": posteriors["H1"],
        "PP2": posteriors["H2"],
        "PP3": posteriors["H3"],
        "PP4": posteriors["H4"],
        "log_weights": log_weights,
        "n_variants": int(beta1_arr.size),
    }
