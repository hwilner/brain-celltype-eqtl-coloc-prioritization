"""Synthetic spike-in tests for the TWAS scaffolding.

All tests use simulated genotypes, expression vectors, and GWAS z-scores
with planted ground truth; no real GWAS or eQTL data are touched.
Genotypes are drawn as correlated Gaussian dosages from a planted AR(1)
LD matrix, expression is simulated from known causal variants, and GWAS
z-scores are drawn either from the null ``N(0, S)`` or with a planted
expression-mediated mean ``c * S w``. Each test asserts that the
``src.twas`` pipeline recovers the planted answer or behaves as its
closed form dictates.
"""

import math
import unittest

import numpy as np

from src.twas import (
    DEFAULT_LAMBDAS,
    fit_twas_weights,
    predict_expression,
    twas_association,
)

N_SNPS = 60
LD_RHO = 0.3
CAUSAL_INDICES = (10, 25, 47)
CAUSAL_EFFECTS = (0.5, -0.4, 0.3)
EXPRESSION_NOISE_SD = 0.3
N_TRAIN = 400
N_HELD_OUT = 2000


def simulate_ld_matrix(n_snps=N_SNPS, rho=LD_RHO):
    """Planted AR(1) LD correlation matrix.

    Args:
        n_snps: Number of variants along the simulated cis window.
        rho: Autocorrelation between adjacent variants; ``S[i, j]`` is
            ``rho ** |i - j|``.

    Returns:
        A symmetric positive-definite (n_snps, n_snps) correlation matrix
        with unit diagonal.
    """
    index = np.arange(n_snps)
    return rho ** np.abs(index[:, None] - index[None, :])


LD_MATRIX = simulate_ld_matrix()
LD_CHOLESKY = np.linalg.cholesky(LD_MATRIX)


def simulate_genotypes(n_samples, seed):
    """Correlated Gaussian dosages whose covariance matches ``LD_MATRIX``.

    Args:
        n_samples: Number of samples (rows) to draw.
        seed: Seed for the draw, making the simulation deterministic.

    Returns:
        An (n_samples, N_SNPS) matrix with column correlation given by
        ``LD_MATRIX``.
    """
    rng = np.random.default_rng(seed)
    return rng.standard_normal((n_samples, N_SNPS)) @ LD_CHOLESKY.T


def simulate_expression(genotypes, seed):
    """Expression from the planted causal variants plus Gaussian noise.

    Args:
        genotypes: Matrix from ``simulate_genotypes``.
        seed: Seed for the noise draw.

    Returns:
        A one-dimensional expression vector whose genetic component is
        carried exactly by ``CAUSAL_INDICES`` with ``CAUSAL_EFFECTS``.
    """
    rng = np.random.default_rng(seed)
    beta = np.zeros(N_SNPS)
    beta[list(CAUSAL_INDICES)] = CAUSAL_EFFECTS
    return genotypes @ beta + rng.normal(0.0, EXPRESSION_NOISE_SD, size=genotypes.shape[0])


def simulate_gwas_z(weights, effect_scale, seed):
    """GWAS z-scores with a planted expression-mediated mean.

    Draws ``z ~ N(effect_scale * S w, S)``: at ``effect_scale == 0`` this
    is the exact null of the burden test, and nonzero values plant a
    mediation-consistent signal whose expected test statistic grows like
    ``effect_scale * sqrt(w' S w)``.

    Args:
        weights: Expression weight vector ``w``.
        effect_scale: Multiplier on the planted mean ``S w``; zero gives
            the null.
        seed: Seed for the draw.

    Returns:
        A one-dimensional array of GWAS z-scores at the N_SNPS variants.
    """
    rng = np.random.default_rng(seed)
    mean = effect_scale * (LD_MATRIX @ weights)
    return mean + LD_CHOLESKY @ rng.standard_normal(N_SNPS)


def fitted_model():
    """Fit the weights pipeline on the standard simulated training set."""
    genotypes = simulate_genotypes(N_TRAIN, seed=101)
    expression = simulate_expression(genotypes, seed=102)
    return fit_twas_weights(genotypes, expression)


class TestWeightsPipelineRecoversPlantedSignal(unittest.TestCase):
    """The fitted weights recover the planted expression model."""

    def test_held_out_prediction_recovers_planted_expression(self):
        model = fitted_model()
        genotypes = simulate_genotypes(N_HELD_OUT, seed=103)
        expression = simulate_expression(genotypes, seed=104)
        predicted = predict_expression(model, genotypes)
        residual = expression - predicted
        r_squared = 1.0 - float(residual @ residual) / float(
            (expression - expression.mean()) @ (expression - expression.mean())
        )
        self.assertGreaterEqual(r_squared, 0.6)

    def test_planted_causal_variants_dominate_weights(self):
        model = fitted_model()
        weights = model["weights"]
        top_six = set(np.argsort(-np.abs(weights))[: 2 * len(CAUSAL_INDICES)].tolist())
        for index, effect in zip(CAUSAL_INDICES, CAUSAL_EFFECTS):
            self.assertIn(index, top_six)
            self.assertEqual(math.copysign(1.0, weights[index]), math.copysign(1.0, effect))

    def test_weights_correlate_with_planted_effects(self):
        model = fitted_model()
        beta = np.zeros(N_SNPS)
        beta[list(CAUSAL_INDICES)] = CAUSAL_EFFECTS
        correlation = float(np.corrcoef(model["weights"], beta)[0, 1])
        self.assertGreaterEqual(correlation, 0.8)

    def test_weights_pipeline_deterministic_end_to_end(self):
        first = fitted_model()
        second = fitted_model()
        self.assertEqual(first["lambda"], second["lambda"])
        self.assertEqual(first["gcv_by_lambda"], second["gcv_by_lambda"])
        for key in ("weights", "snp_means", "snp_sds"):
            self.assertTrue(np.array_equal(first[key], second[key]), msg=key)
        genotypes = simulate_genotypes(50, seed=105)
        self.assertTrue(
            np.array_equal(
                predict_expression(first, genotypes),
                predict_expression(second, genotypes),
            )
        )


class TestWeightFitProperties(unittest.TestCase):
    """Structural properties of the fit, independent of ground truth."""

    def test_gcv_selects_one_grid_member(self):
        model = fitted_model()
        self.assertIn(model["lambda"], DEFAULT_LAMBDAS)
        self.assertEqual(set(model["gcv_by_lambda"]), set(DEFAULT_LAMBDAS))
        self.assertTrue(all(np.isfinite(v) for v in model["gcv_by_lambda"].values()))

    def test_perfectly_collinear_variants_still_fit(self):
        # Duplicated columns make the Gram matrix singular; the positive
        # ridge penalty keeps the system solvable and the fit finite.
        rng = np.random.default_rng(106)
        base = rng.standard_normal((100, 4))
        genotypes = np.column_stack([base, base[:, 0]])
        expression = genotypes[:, 0] * 0.8 + rng.normal(0.0, 0.2, size=100)
        model = fit_twas_weights(genotypes, expression)
        self.assertTrue(np.all(np.isfinite(model["weights"])))
        self.assertTrue(np.all(np.isfinite(predict_expression(model, genotypes))))

    def test_single_variant_window_fits(self):
        rng = np.random.default_rng(107)
        genotypes = rng.standard_normal((80, 1))
        expression = 2.0 * genotypes[:, 0] + rng.normal(0.0, 0.5, size=80)
        model = fit_twas_weights(genotypes, expression)
        self.assertEqual(model["weights"].shape, (1,))
        self.assertGreater(model["weights"][0], 0.0)


class TestAssociationTestRecoversPlantedSignal(unittest.TestCase):
    """The burden test detects planted mediation and respects the null."""

    def test_planted_mediation_is_detected(self):
        model = fitted_model()
        gwas_z = simulate_gwas_z(model["weights"], effect_scale=10.0, seed=201)
        result = twas_association(model["weights"], gwas_z, LD_MATRIX)
        self.assertGreater(result["z"], 5.0)
        self.assertLessEqual(result["p_value"], 1e-6)

    def test_opposite_direction_flips_sign(self):
        model = fitted_model()
        gwas_z = simulate_gwas_z(model["weights"], effect_scale=-10.0, seed=201)
        result = twas_association(model["weights"], gwas_z, LD_MATRIX)
        self.assertLess(result["z"], -5.0)
        self.assertLessEqual(result["p_value"], 1e-6)

    def test_null_locus_stays_nonsignificant(self):
        model = fitted_model()
        gwas_z = simulate_gwas_z(model["weights"], effect_scale=0.0, seed=202)
        result = twas_association(model["weights"], gwas_z, LD_MATRIX)
        self.assertGreater(result["p_value"], 0.01)

    def test_null_calibration_over_many_draws(self):
        # Under z ~ N(0, S) the statistic is standard normal, so the
        # two-sided 5% rejection rate over 500 seeded draws should land
        # near 0.05 (a wide band keeps the deterministic test robust).
        model = fitted_model()
        rng = np.random.default_rng(203)
        draws = LD_CHOLESKY @ rng.standard_normal((N_SNPS, 500))
        denominator = math.sqrt(float(model["weights"] @ LD_MATRIX @ model["weights"]))
        z_stats = (model["weights"] @ draws) / denominator
        rejection_fraction = float(np.mean(np.abs(z_stats) >= 1.959963985))
        self.assertGreaterEqual(rejection_fraction, 0.02)
        self.assertLessEqual(rejection_fraction, 0.10)

    def test_null_calibration_through_public_api(self):
        # The same calibration check driven through twas_association itself.
        # The test above recomputes the statistic inline and therefore
        # cannot catch a defect in the function under test.
        model = fitted_model()
        rng = np.random.default_rng(203)
        draws = LD_CHOLESKY @ rng.standard_normal((N_SNPS, 500))
        rejections = sum(
            1
            for column in draws.T
            if twas_association(model["weights"], column, LD_MATRIX)["p_value"] < 0.05
        )
        rejection_fraction = rejections / draws.shape[1]
        self.assertGreaterEqual(rejection_fraction, 0.02)
        self.assertLessEqual(rejection_fraction, 0.10)


class TestAssociationTestProperties(unittest.TestCase):
    """The statistic matches its closed form and invariance properties."""

    def test_z_matches_manual_formula(self):
        model = fitted_model()
        gwas_z = simulate_gwas_z(model["weights"], effect_scale=3.0, seed=204)
        result = twas_association(model["weights"], gwas_z, LD_MATRIX)
        manual = float(model["weights"] @ gwas_z) / math.sqrt(result["weight_variance"])
        self.assertAlmostEqual(result["z"], manual, places=15)

    def test_p_value_matches_exact_normal_tail(self):
        model = fitted_model()
        gwas_z = simulate_gwas_z(model["weights"], effect_scale=3.0, seed=205)
        result = twas_association(model["weights"], gwas_z, LD_MATRIX)
        self.assertAlmostEqual(
            result["p_value"], math.erfc(abs(result["z"]) / math.sqrt(2.0)), places=20
        )

    def test_weight_scaling_leaves_z_unchanged(self):
        # Multiplying all weights by a positive constant rescales both the
        # numerator and the denominator of Z identically.
        model = fitted_model()
        gwas_z = simulate_gwas_z(model["weights"], effect_scale=3.0, seed=206)
        base = twas_association(model["weights"], gwas_z, LD_MATRIX)
        scaled = twas_association(3.7 * model["weights"], gwas_z, LD_MATRIX)
        self.assertAlmostEqual(scaled["z"], base["z"], places=12)

    def test_single_variant_test_reduces_to_signed_z(self):
        # With one variant, Z = sign(w) * z: the weight only orients the
        # association direction.
        positive = twas_association([2.0], [1.5], [[1.0]])
        negative = twas_association([-2.0], [1.5], [[1.0]])
        self.assertAlmostEqual(positive["z"], 1.5, places=15)
        self.assertAlmostEqual(negative["z"], -1.5, places=15)
        self.assertEqual(positive["p_value"], negative["p_value"])

    def test_result_reports_dimensions(self):
        model = fitted_model()
        gwas_z = simulate_gwas_z(model["weights"], effect_scale=0.0, seed=207)
        result = twas_association(model["weights"], gwas_z, LD_MATRIX)
        self.assertEqual(result["n_snps"], N_SNPS)
        self.assertGreater(result["weight_variance"], 0.0)


class TestInputValidation(unittest.TestCase):
    """Malformed inputs raise rather than silently producing numbers."""

    def test_one_dimensional_genotypes_raise(self):
        with self.assertRaises(ValueError):
            fit_twas_weights([0.1, 0.2, 0.3], [1.0, 2.0, 3.0])

    def test_non_numeric_genotypes_raise_type_error(self):
        with self.assertRaises(TypeError):
            fit_twas_weights([["x", "y"], ["z", "w"]], [1.0, 2.0])

    def test_non_finite_expression_raises(self):
        genotypes = simulate_genotypes(20, seed=108)
        expression = simulate_expression(genotypes, seed=109)
        expression[3] = np.nan
        with self.assertRaises(ValueError):
            fit_twas_weights(genotypes, expression)

    def test_sample_count_mismatch_raises(self):
        with self.assertRaises(ValueError):
            fit_twas_weights(simulate_genotypes(20, seed=110), [1.0, 2.0, 3.0])

    def test_single_sample_raises(self):
        with self.assertRaises(ValueError):
            fit_twas_weights(simulate_genotypes(1, seed=111), [1.0])

    def test_constant_variant_raises(self):
        genotypes = simulate_genotypes(50, seed=112)
        genotypes[:, 7] = 1.0
        with self.assertRaises(ValueError):
            fit_twas_weights(genotypes, simulate_expression(genotypes, seed=113))

    def test_empty_lambda_grid_raises(self):
        genotypes = simulate_genotypes(20, seed=114)
        with self.assertRaises(ValueError):
            fit_twas_weights(genotypes, simulate_expression(genotypes, seed=115), lambdas=())

    def test_non_positive_lambda_raises(self):
        genotypes = simulate_genotypes(20, seed=116)
        with self.assertRaises(ValueError):
            fit_twas_weights(genotypes, simulate_expression(genotypes, seed=117), lambdas=(0.0, 1.0))

    def test_predict_variant_mismatch_raises(self):
        model = fitted_model()
        with self.assertRaises(ValueError):
            predict_expression(model, simulate_genotypes(10, seed=118)[:, :5])

    def test_association_weight_z_length_mismatch_raises(self):
        with self.assertRaises(ValueError):
            twas_association([1.0, 2.0], [0.5], np.eye(2))

    def test_association_non_square_ld_raises(self):
        with self.assertRaises(ValueError):
            twas_association([1.0, 2.0], [0.5, 0.5], np.ones((2, 3)))

    def test_association_ld_dimension_mismatch_raises(self):
        with self.assertRaises(ValueError):
            twas_association([1.0, 2.0], [0.5, 0.5], np.eye(3))

    def test_association_asymmetric_ld_raises(self):
        ld = np.eye(3)
        ld[0, 1] = 0.4
        with self.assertRaises(ValueError):
            twas_association([1.0, 1.0, 1.0], [0.1, 0.2, 0.3], ld)

    def test_association_non_unit_diagonal_raises(self):
        ld = np.eye(3) * 2.0
        with self.assertRaises(ValueError):
            twas_association([1.0, 1.0, 1.0], [0.1, 0.2, 0.3], ld)

    def test_association_indefinite_ld_raises(self):
        # A symmetric, unit-diagonal matrix with a negative eigenvalue is
        # not a correlation matrix, so the null z ~ N(0, S) does not exist
        # and the reported p-value would not be a p-value.
        ld = np.array([[1.0, 1.5], [1.5, 1.0]])
        self.assertLess(np.min(np.linalg.eigvalsh(ld)), 0.0)
        with self.assertRaises(ValueError):
            twas_association([1.0, 1.0], [0.1, 0.2], ld)

    def test_association_singular_psd_ld_is_accepted(self):
        # A rank-deficient but valid correlation matrix stays acceptable.
        # Its computed smallest eigenvalue is a tiny negative number
        # (-5.8e-16) produced by the eigensolver's round-off, not
        # indefiniteness, so the check must tolerate it.
        ld = np.ones((3, 3))
        self.assertLess(np.min(np.linalg.eigvalsh(ld)), 0.0)
        result = twas_association([1.0, 1.0, 1.0], [0.1, 0.2, 0.3], ld)
        self.assertGreater(result["weight_variance"], 0.0)

    def test_association_mildly_indefinite_ld_raises(self):
        # The negative eigenvalue here is small but far above the
        # round-off tolerance, so the matrix is refused.
        ld = np.array([[1.0, 1.0 + 1e-6], [1.0 + 1e-6, 1.0]])
        self.assertLess(np.min(np.linalg.eigvalsh(ld)), -1e-8 * np.max(np.linalg.eigvalsh(ld)))
        with self.assertRaises(ValueError):
            twas_association([1.0, 1.0], [0.1, 0.2], ld)

    def test_association_numerically_psd_ld_is_accepted(self):
        # The smallest eigenvalue is negative but within the round-off
        # tolerance of the eigensolver, so the matrix is accepted.
        ld = np.array([[1.0, 1.0 + 1e-10], [1.0 + 1e-10, 1.0]])
        result = twas_association([1.0, 1.0], [0.1, 0.2], ld)
        self.assertGreater(result["weight_variance"], 0.0)

    def test_association_all_zero_weights_raise(self):
        with self.assertRaises(ValueError):
            twas_association([0.0, 0.0], [0.5, 0.5], np.eye(2))

    def test_association_non_finite_z_raises(self):
        with self.assertRaises(ValueError):
            twas_association([1.0, 2.0], [0.5, np.inf], np.eye(2))

    def test_association_non_numeric_weights_raise_type_error(self):
        with self.assertRaises(TypeError):
            twas_association(["a", "b"], [0.5, 0.5], np.eye(2))


if __name__ == "__main__":
    unittest.main()
