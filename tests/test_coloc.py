"""Synthetic spike-in tests for the coloc posterior computation.

All tests use simulated summary statistics with planted ground truth; no
real GWAS or eQTL data are touched. Each simulated locus has a known
correct hypothesis, and the test asserts that ``src.coloc`` assigns it the
dominant posterior probability.
"""

import math
import unittest

import numpy as np

from src.coloc import (
    DEFAULT_P12,
    coloc_posteriors,
    log_approximate_bayes_factors,
)

N_VARIANTS = 200
STANDARD_ERROR = 0.02
CAUSAL_EFFECT = 0.2  # z = 10 at the planted causal variants
RANDOM_SEED = 20260928


def simulate_locus(causal_index_1=None, causal_index_2=None, seed=RANDOM_SEED):
    """Simulate one locus of summary statistics with planted causal variants.

    Args:
        causal_index_1: Variant index causal for trait 1, or None.
        causal_index_2: Variant index causal for trait 2, or None.

    Returns:
        Dict with beta/se arrays for both traits. Non-causal variants draw
        their estimates from the null (mean zero); causal variants from a
        distribution centered on ``CAUSAL_EFFECT``.
    """
    rng = np.random.default_rng(seed)

    def draw(causal_index):
        mean = np.zeros(N_VARIANTS)
        if causal_index is not None:
            mean[causal_index] = CAUSAL_EFFECT
        beta = rng.normal(loc=mean, scale=STANDARD_ERROR)
        se = np.full(N_VARIANTS, STANDARD_ERROR)
        return beta, se

    beta1, se1 = draw(causal_index_1)
    beta2, se2 = draw(causal_index_2)
    return {"beta1": beta1, "se1": se1, "beta2": beta2, "se2": se2}


class TestColocPosteriorsRecoverPlantedHypotheses(unittest.TestCase):
    """Each planted locus type must return its correct hypothesis dominant."""

    def test_shared_causal_variant_recovers_h4(self):
        locus = simulate_locus(causal_index_1=57, causal_index_2=57, seed=11)
        result = coloc_posteriors(**locus)
        self.assertGreaterEqual(result["PP4"], 0.8)
        self.assertGreater(result["PP4"], result["PP3"])

    def test_two_distinct_causal_variants_recover_h3(self):
        locus = simulate_locus(causal_index_1=23, causal_index_2=140, seed=12)
        result = coloc_posteriors(**locus)
        self.assertGreaterEqual(result["PP3"], 0.8)
        self.assertLess(result["PP4"], result["PP3"])

    def test_null_locus_recovers_h0(self):
        locus = simulate_locus(seed=13)
        result = coloc_posteriors(**locus)
        self.assertGreater(result["PP0"], 0.95)

    def test_trait1_only_recovers_h1(self):
        locus = simulate_locus(causal_index_1=80, seed=14)
        result = coloc_posteriors(**locus)
        self.assertGreater(result["PP1"], 0.8)

    def test_trait2_only_recovers_h2(self):
        locus = simulate_locus(causal_index_2=105, seed=15)
        result = coloc_posteriors(**locus)
        self.assertGreater(result["PP2"], 0.8)


class TestColocPosteriorProperties(unittest.TestCase):
    """Structural and numerical properties independent of ground truth."""

    def test_posteriors_sum_to_one(self):
        locus = simulate_locus(causal_index_1=57, causal_index_2=57, seed=16)
        result = coloc_posteriors(**locus)
        total = sum(result[f"PP{i}"] for i in range(5))
        self.assertAlmostEqual(total, 1.0, places=12)

    def test_deterministic_repeated_calls(self):
        locus = simulate_locus(causal_index_1=23, causal_index_2=140, seed=17)
        first = coloc_posteriors(**locus)
        second = coloc_posteriors(**locus)
        self.assertEqual(first, second)

    def test_stronger_shared_prior_raises_pp4(self):
        locus = simulate_locus(causal_index_1=57, causal_index_2=57, seed=18)
        baseline = coloc_posteriors(**locus)
        stronger = coloc_posteriors(p12=DEFAULT_P12 * 10.0, **locus)
        self.assertGreater(stronger["PP4"], baseline["PP4"])

    def test_single_variant_locus_has_zero_h3(self):
        result = coloc_posteriors(
            beta1=[CAUSAL_EFFECT], se1=[STANDARD_ERROR],
            beta2=[CAUSAL_EFFECT], se2=[STANDARD_ERROR],
        )
        self.assertEqual(result["PP3"], 0.0)
        self.assertEqual(result["log_weights"]["H3"], -math.inf)
        self.assertGreater(result["PP4"], 0.9)

    def test_n_variants_reported(self):
        locus = simulate_locus(seed=19)
        result = coloc_posteriors(**locus)
        self.assertEqual(result["n_variants"], N_VARIANTS)


class TestLogApproximateBayesFactors(unittest.TestCase):
    """The per-variant ABF helper behaves as its closed form dictates."""

    def test_null_estimate_has_abf_below_one(self):
        labf = log_approximate_bayes_factors(beta=[0.0], se=[STANDARD_ERROR])
        self.assertLess(labf[0], 0.0)

    def test_abf_increases_with_absolute_z(self):
        betas = np.array([0.0, 0.04, 0.1, 0.2])
        ses = np.full(4, STANDARD_ERROR)
        labf = log_approximate_bayes_factors(beta=betas, se=ses)
        self.assertTrue(np.all(np.diff(labf) > 0.0))

    def test_sign_symmetry(self):
        plus = log_approximate_bayes_factors(beta=[0.1], se=[STANDARD_ERROR])
        minus = log_approximate_bayes_factors(beta=[-0.1], se=[STANDARD_ERROR])
        self.assertAlmostEqual(plus[0], minus[0], places=15)


class TestInputValidation(unittest.TestCase):
    """Malformed inputs raise rather than silently producing numbers."""

    def test_mismatched_trait_variant_counts_raise(self):
        with self.assertRaises(ValueError):
            coloc_posteriors(
                beta1=[0.0, 0.0], se1=[0.02, 0.02],
                beta2=[0.0], se2=[0.02],
            )

    def test_mismatched_beta_se_lengths_raise(self):
        with self.assertRaises(ValueError):
            log_approximate_bayes_factors(beta=[0.0, 0.0], se=[0.02])

    def test_non_finite_values_raise(self):
        with self.assertRaises(ValueError):
            coloc_posteriors(
                beta1=[0.0, np.nan], se1=[0.02, 0.02],
                beta2=[0.0, 0.0], se2=[0.02, 0.02],
            )

    def test_non_positive_standard_error_raises(self):
        with self.assertRaises(ValueError):
            log_approximate_bayes_factors(beta=[0.0], se=[0.0])

    def test_two_dimensional_input_raises(self):
        with self.assertRaises(ValueError):
            coloc_posteriors(
                beta1=[[0.0], [0.0]], se1=[0.02, 0.02],
                beta2=[0.0, 0.0], se2=[0.02, 0.02],
            )

    def test_empty_input_raises(self):
        with self.assertRaises(ValueError):
            coloc_posteriors(beta1=[], se1=[], beta2=[], se2=[])

    def test_non_positive_prior_raises(self):
        locus = simulate_locus(seed=20)
        with self.assertRaises(ValueError):
            coloc_posteriors(p12=0.0, **locus)

    def test_non_numeric_input_raises_type_error(self):
        with self.assertRaises(TypeError):
            log_approximate_bayes_factors(beta=["x"], se=[0.02])


if __name__ == "__main__":
    unittest.main()
