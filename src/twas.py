"""TWAS scaffolding: weight construction, prediction, and association testing.

Data-free transcriptome-wide association study (TWAS) utilities operating
on in-memory arrays, following the FUSION-style summary-statistic
construction (Gusev et al., 2016):

1. **Weight construction** (``fit_twas_weights``): a ridge-regression
   expression model is fit between cis-window genotypes and an expression
   vector. The ridge penalty is selected over a fixed grid by generalized
   cross-validation (GCV), which is a deterministic function of the data
   (no random folds or restarts). Closed-form linear solves keep the whole
   weights pipeline deterministic end to end: repeated calls on identical
   inputs return bitwise-identical weights.
2. **Prediction** (``predict_expression``): fitted weights are applied to
   new genotype matrices using the training-set centering and scaling
   stored in the returned model.
3. **Association testing** (``twas_association``): the burden-style
   summary-statistic TWAS test ``Z = w'z / sqrt(w'S w)``, where ``w`` are
   the expression weights, ``z`` the GWAS z-scores at the same variants,
   and ``S`` their LD correlation matrix. Under the null ``z ~ N(0, S)``,
   so ``Z`` is standard normal; the two-sided p-value uses the exact
   normal tail via ``math.erfc``.

No data files are read; callers supply arrays from their own loaders. All
development and testing here uses synthetic spike-in data only. The
method-level caveats documented in ``docs/METHODS.md`` (LD-reference
match, expression-model transferability, mediation assumption) apply to
every statistic returned here.
"""

from __future__ import annotations

import math

import numpy as np

DEFAULT_LAMBDAS = (0.01, 0.1, 1.0, 10.0, 100.0, 1000.0)
"""Fixed ridge-penalty grid searched by GCV during weight construction.

Keeping the grid fixed (rather than data-adaptive or randomly searched)
is part of what makes the weights pipeline deterministic end to end.
"""

LD_EIGENVALUE_TOLERANCE = 1e-8
"""Relative tolerance for the smallest eigenvalue an LD matrix may have.

A correlation matrix is positive semi-definite, so its smallest eigenvalue
is zero or positive. The tolerance is expressed relative to the largest
eigenvalue so that a rank-deficient but valid correlation matrix - whose
computed eigenvalues carry round-off of the order of the matrix norm - is
not rejected, while a genuinely indefinite matrix still is.
"""


def _as_finite_matrix(values, name):
    """Return ``values`` as a two-dimensional finite float array.

    Args:
        values: Array-like of numbers, e.g. an (n_samples, n_snps)
            genotype matrix.
        name: Argument name used in error messages.

    Returns:
        A two-dimensional ``numpy.ndarray`` of dtype float.

    Raises:
        TypeError: If ``values`` is not array-like numeric.
        ValueError: If the array is not two-dimensional, has a zero-size
            dimension, or contains non-finite values.
    """
    try:
        arr = np.asarray(values, dtype=float)
    except (TypeError, ValueError) as exc:
        raise TypeError(f"{name} must be array-like numeric, got {type(values).__name__}") from exc
    if arr.ndim != 2:
        raise ValueError(f"{name} must be two-dimensional, got shape {arr.shape}")
    if 0 in arr.shape:
        raise ValueError(f"{name} must be non-empty in both dimensions, got shape {arr.shape}")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} must contain only finite values")
    return arr


def _as_finite_series(values, name):
    """Return ``values`` as a one-dimensional finite float array.

    Mirrors the validation contract of ``src.coloc._as_finite_series`` so
    both modules reject malformed inputs identically.

    Args:
        values: Array-like of numbers.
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
        raise ValueError(f"{name} must contain at least one entry")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} must contain only finite values")
    return arr


def _validate_lambdas(lambdas):
    """Return the ridge-penalty grid as a tuple of positive finite floats.

    Args:
        lambdas: Iterable of candidate ridge penalties, or ``None`` to use
            ``DEFAULT_LAMBDAS``.

    Returns:
        Tuple of positive finite floats with at least one entry.

    Raises:
        ValueError: If the grid is empty or any entry is non-positive or
            non-finite.
    """
    grid = DEFAULT_LAMBDAS if lambdas is None else tuple(lambdas)
    if len(grid) == 0:
        raise ValueError("lambdas must contain at least one candidate penalty")
    for lam in grid:
        if not np.isfinite(lam) or lam <= 0.0:
            raise ValueError(f"each ridge penalty must be a positive finite number, got {lam!r}")
    return tuple(float(lam) for lam in grid)


def _ridge_fit_gcv(x_std, y_centered, lambdas):
    """Fit ridge weights for every grid penalty and pick by GCV.

    For penalty ``lam`` the weights solve
    ``(X'X + lam * I) w = X'y`` on standardized genotypes. The generalized
    cross-validation score is

    ``GCV(lam) = n * SSE(lam) / (n - df(lam))**2`` with effective degrees
    of freedom ``df(lam) = tr((X'X + lam I)^-1 X'X)``,

    a fully deterministic function of the data (no random folds), which is
    why it is used here instead of k-fold cross-validation.

    Args:
        x_std: Standardized (n_samples, n_snps) genotype matrix.
        y_centered: Centered (n_samples,) expression vector.
        lambdas: Tuple of positive ridge penalties.

    Returns:
        Dict with ``"weights"`` (chosen model), ``"lambda"`` (chosen
        penalty), and ``"gcv_by_lambda"`` mapping each penalty to its GCV
        score, for diagnostics.
    """
    n_samples = x_std.shape[0]
    gram = x_std.T @ x_std
    xty = x_std.T @ y_centered
    identity = np.eye(x_std.shape[1])

    best = None
    gcv_by_lambda = {}
    for lam in lambdas:
        system = gram + lam * identity
        weights = np.linalg.solve(system, xty)
        # Effective degrees of freedom: tr(A^-1 X'X) solved in one pass.
        dof = float(np.trace(np.linalg.solve(system, gram)))
        residual = y_centered - x_std @ weights
        sse = float(residual @ residual)
        # dof is strictly below n for lam > 0, so the denominator is safe.
        gcv = n_samples * sse / (n_samples - dof) ** 2
        gcv_by_lambda[lam] = gcv
        if best is None or gcv < best[0]:
            best = (gcv, lam, weights)

    _, chosen_lambda, chosen_weights = best
    return {
        "weights": chosen_weights,
        "lambda": chosen_lambda,
        "gcv_by_lambda": gcv_by_lambda,
    }


def fit_twas_weights(genotypes, expression, lambdas=None):
    """Fit deterministic ridge expression weights for one gene's cis window.

    Genotypes are centered and scaled per variant (zero-variance variants
    are rejected, since they carry no signal and break standardization);
    expression is centered. The ridge penalty is chosen by GCV over a fixed
    grid, and all fits use closed-form linear solves, so the pipeline is
    deterministic end to end: identical inputs always produce
    bitwise-identical weights.

    Args:
        genotypes: (n_samples, n_snps) matrix of cis-window genotypes or
            dosages; rows are samples, columns are variants.
        expression: (n_samples,) expression values for the same samples.
        lambdas: Optional ridge-penalty grid; defaults to
            ``DEFAULT_LAMBDAS``. Every entry must be positive.

    Returns:
        A dict model with:

        - ``"weights"``: (n_snps,) ridge weights on the standardized
          genotype scale.
        - ``"lambda"``: the GCV-selected ridge penalty.
        - ``"gcv_by_lambda"``: dict of GCV score per grid penalty.
        - ``"snp_means"`` / ``"snp_sds"``: training-set centering and
          scaling needed to apply the model to new genotypes.
        - ``"intercept"``: training mean of the expression vector.
        - ``"n_samples"`` / ``"n_snps"``: training dimensions.

    Raises:
        TypeError: On non-numeric input.
        ValueError: On wrong dimensionality, empty input, non-finite
            values, sample-count mismatch, fewer than two samples,
            constant variants, or an invalid penalty grid.
    """
    x = _as_finite_matrix(genotypes, "genotypes")
    y = _as_finite_series(expression, "expression")
    if x.shape[0] != y.shape[0]:
        raise ValueError(
            "genotypes and expression must share one sample set; "
            f"got {x.shape[0]} genotype rows and {y.shape[0]} expression values"
        )
    if x.shape[0] < 2:
        raise ValueError(f"at least two samples are required, got {x.shape[0]}")
    grid = _validate_lambdas(lambdas)

    snp_means = x.mean(axis=0)
    snp_sds = x.std(axis=0, ddof=1)
    constant = np.flatnonzero(snp_sds == 0.0)
    if constant.size:
        raise ValueError(
            "constant variants carry no signal and cannot be standardized; "
            f"drop them first (column indices: {constant.tolist()})"
        )

    x_std = (x - snp_means) / snp_sds
    y_centered = y - y.mean()
    fit = _ridge_fit_gcv(x_std, y_centered, grid)

    return {
        "weights": fit["weights"],
        "lambda": fit["lambda"],
        "gcv_by_lambda": fit["gcv_by_lambda"],
        "snp_means": snp_means,
        "snp_sds": snp_sds,
        "intercept": float(y.mean()),
        "n_samples": int(x.shape[0]),
        "n_snps": int(x.shape[1]),
    }


def predict_expression(model, genotypes):
    """Apply fitted expression weights to new genotypes.

    New genotypes are standardized with the training-set means and
    standard deviations stored in ``model`` (never with their own), so
    predictions stay on the training scale and are deterministic.

    Args:
        model: Dict returned by ``fit_twas_weights``.
        genotypes: (n_samples, n_snps) matrix with variants in the same
            column order used for fitting.

    Returns:
        A one-dimensional ``numpy.ndarray`` of predicted expression
        values, one per sample.

    Raises:
        TypeError: On non-numeric input.
        ValueError: On wrong dimensionality, non-finite values, or a
            variant-count mismatch with the fitted model.
    """
    x = _as_finite_matrix(genotypes, "genotypes")
    if x.shape[1] != model["n_snps"]:
        raise ValueError(
            f"model expects {model['n_snps']} variants per sample, got {x.shape[1]}"
        )
    x_std = (x - model["snp_means"]) / model["snp_sds"]
    return model["intercept"] + x_std @ model["weights"]


def _require_positive_semi_definite(ld):
    """Reject an LD matrix that is not a valid correlation matrix.

    A correlation matrix is positive semi-definite by construction, so a
    negative eigenvalue means the caller supplied a matrix that cannot be an
    LD correlation matrix. The burden test is calibrated on the null
    ``z ~ N(0, S)``, which is not a valid Gaussian draw for an indefinite
    ``S``; the resulting z statistic would then not be standard normal and
    the reported p-value would not be a p-value. The matrix is therefore
    refused rather than silently accepted.

    Args:
        ld: Symmetric, unit-diagonal (n_snps, n_snps) matrix.

    Raises:
        ValueError: If the matrix has an eigenvalue below
            ``-LD_EIGENVALUE_TOLERANCE`` times its largest eigenvalue.
    """
    # Symmetrize first: the symmetry check upstream uses a tolerance, so a
    # residual asymmetry of the order of that tolerance must not reach the
    # eigensolver, which reads a single triangle of the matrix.
    symmetric = 0.5 * (ld + ld.T)
    eigenvalues = np.linalg.eigvalsh(symmetric)
    smallest = float(np.min(eigenvalues))
    largest = float(np.max(eigenvalues))
    if smallest < -LD_EIGENVALUE_TOLERANCE * largest:
        raise ValueError(
            "ld_matrix must be positive semi-definite to be a correlation "
            f"matrix; its smallest eigenvalue is {smallest:.6g}"
        )


def twas_association(weights, gwas_z, ld_matrix):
    """Burden-style summary-statistic TWAS association test.

    The test statistic is ``Z = w'z / sqrt(w'S w)`` with ``w`` the
    expression weights, ``z`` the GWAS z-scores at the same variants, and
    ``S`` the LD correlation matrix. Under the null of no genetically
    mediated association, ``z ~ N(0, S)`` marginally, so ``w'z`` has
    variance ``w'S w`` and ``Z`` is standard normal.

    Args:
        weights: (n_snps,) expression weights, e.g. from
            ``fit_twas_weights``.
        gwas_z: (n_snps,) GWAS z-scores at the same variants in the same
            order.
        ld_matrix: (n_snps, n_snps) LD correlation matrix for the variant
            set; must be symmetric with unit diagonal and positive
            semi-definite.

    Returns:
        A dict with:

        - ``"z"``: the TWAS z statistic; its sign is the direction of the
          expression-mediated association.
        - ``"p_value"``: two-sided normal p-value, computed exactly via
          ``math.erfc``.
        - ``"weight_variance"``: the denominator term ``w'S w``.
        - ``"n_snps"``: number of variants in the test.

    Raises:
        TypeError: On non-numeric input.
        ValueError: On dimensionality or length mismatches, non-finite
            values, an asymmetric, non-unit-diagonal or non-positive-semi-
            definite LD matrix, or a non-positive ``w'S w`` (which, for a
            positive semi-definite ``S``, means all-zero weights).
    """
    w = _as_finite_series(weights, "weights")
    z = _as_finite_series(gwas_z, "gwas_z")
    if w.shape != z.shape:
        raise ValueError(
            f"weights and gwas_z must cover the same variants; got {w.size} and {z.size}"
        )
    ld = _as_finite_matrix(ld_matrix, "ld_matrix")
    if ld.shape[0] != ld.shape[1]:
        raise ValueError(f"ld_matrix must be square, got shape {ld.shape}")
    if ld.shape[0] != w.size:
        raise ValueError(
            f"ld_matrix dimension {ld.shape[0]} does not match {w.size} weights"
        )
    if not np.allclose(ld, ld.T, rtol=1e-8, atol=1e-10):
        raise ValueError("ld_matrix must be symmetric (it is a correlation matrix)")
    if not np.allclose(np.diag(ld), 1.0, rtol=1e-8, atol=1e-10):
        raise ValueError("ld_matrix must have unit diagonal (it is a correlation matrix)")
    _require_positive_semi_definite(ld)

    weight_variance = float(w @ ld @ w)
    if weight_variance <= 0.0:
        raise ValueError(
            "w'S w must be positive; got non-positive weight variance "
            "(all-zero weights or a non-positive-semidefinite LD matrix)"
        )
    z_stat = float(w @ z) / math.sqrt(weight_variance)
    # Two-sided normal tail, exact via the complementary error function.
    p_value = math.erfc(abs(z_stat) / math.sqrt(2.0))
    return {
        "z": z_stat,
        "p_value": p_value,
        "weight_variance": weight_variance,
        "n_snps": int(w.size),
    }
