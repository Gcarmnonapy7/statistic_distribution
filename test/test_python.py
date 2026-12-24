"""Checks the Python module itself. The numerical results are tested in test_distributions.cpp.

Run with: pip install . && python test/test_python.py
"""
import unittest

import statistic_distributions as sd


class TestPythonModule(unittest.TestCase):
    def test_every_distribution(self):
        distributions = [
            sd.Bernoulli(0.3), sd.DiscreteUniform(1, 6), sd.Binomial(10, 0.3), sd.Poisson(4.0), sd.Geometric(0.2),
            sd.NegativeBinomial(3, 0.4), sd.Hypergeometric(50, 20, 10), sd.Normal(5.0, 2.0), sd.Uniform(1.0, 3.0),
            sd.Exponential(0.5), sd.Gamma(2.0, 3.0), sd.Beta(2.0, 5.0), sd.ChiSquared(3.0), sd.StudentT(4.0),
            sd.FisherF(3.0, 9.0), sd.LogNormal(0.0, 1.0), sd.Weibull(1.5, 2.0),
        ]
        for distribution in distributions:
            with self.subTest(distribution):
                median = distribution.quantile(0.5)
                density = distribution.pmf if hasattr(distribution, "pmf") else distribution.pdf
                self.assertGreater(density(median), 0.0)
                self.assertGreaterEqual(distribution.cdf(median), 0.5 - 1e-12)
                self.assertEqual(len(distribution.sample(5)), 5)
                self.assertEqual(type(distribution.sample()), type(median))

    def test_fit_returns_the_same_object(self):
        normal = sd.Normal()
        self.assertIs(normal.fit([1.0, 3.0]), normal)
        self.assertEqual((normal.mean, normal.std), (2.0, 1.0))
        self.assertEqual(repr(normal), "Normal(mean=2.0, std=1.0)")

    def test_seed(self):
        sd.seed(42)
        first = sd.Gamma(2.0, 1.0).sample(10)
        sd.seed(42)
        self.assertEqual(first, sd.Gamma(2.0, 1.0).sample(10))

    def test_inference(self):
        lower, upper = sd.confidence_interval.mean([1.0, 2.0, 3.0], confidence=0.9)
        self.assertTrue(lower < 2.0 < upper)
        two_sided = sd.hypothesis_test.t_test([1.0, 2.0, 4.0], mean=1.0)
        greater = sd.hypothesis_test.t_test([1.0, 2.0, 4.0], mean=1.0, alternative=sd.Alternative.Greater)
        self.assertAlmostEqual(two_sided.p_value, 2 * greater.p_value)
        self.assertEqual(sd.expected_value([1.0, 2.0], [0.5, 0.5], lambda x: x * x), 2.5)

    def test_errors(self):
        with self.assertRaises(ValueError):
            sd.Normal(0.0, -1.0)
        with self.assertRaises(OverflowError):
            sd.Geometric(1e-12).quantile(0.5)
        with self.assertRaises(TypeError):
            sd.Normal().fit(["a", "b"])


if __name__ == "__main__":
    unittest.main()
