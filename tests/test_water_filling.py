import unittest

import numpy as np

from hbf.water_filling import water_filling, weighted_water_filling


class TestWaterFilling(unittest.TestCase):
    def test_kkt_optimality_and_power_budget(self) -> None:
        sv = np.array([10.0, 4.0, 1.0, 0.2])
        total_power = 2.0
        sigma_sq = 1.0
        powers = water_filling(sv, total_power, sigma_sq)

        self.assertTrue(np.all(powers >= 0.0))
        self.assertAlmostEqual(float(np.sum(powers)), total_power, places=12)

        gains = (sv ** 2) / sigma_sq
        active = powers > 0.0
        water_levels = powers[active] + 1.0 / gains[active]
        self.assertTrue(np.allclose(water_levels, water_levels[0]))
        if np.any(~active):
            self.assertTrue(np.all(1.0 / gains[~active] >= water_levels[0] - 1e-12))

    def test_low_snr_cutoff_and_symmetry(self) -> None:
        powers_cutoff = water_filling(np.array([2.0, 0.1]), 0.5, 1.0)
        self.assertAlmostEqual(float(powers_cutoff[0]), 0.5)
        self.assertAlmostEqual(float(powers_cutoff[1]), 0.0)

        powers_sym = water_filling(np.array([3.0, 3.0, 3.0]), 6.0, 1.0)
        self.assertTrue(np.allclose(powers_sym, np.array([2.0, 2.0, 2.0])))

    def test_edge_cases(self) -> None:
        self.assertTrue(np.array_equal(water_filling(np.array([1.0, 2.0]), 0.0, 1.0), np.zeros(2)))
        self.assertEqual(water_filling(np.array([]), 5.0, 1.0).shape, (0,))
        self.assertTrue(np.array_equal(water_filling(np.array([0.0, 0.0]), 5.0, 1.0), np.zeros(2)))

    def test_validation(self) -> None:
        with self.assertRaises(ValueError):
            water_filling(np.array([1.0]), 1.0, 0.0)
        with self.assertRaises(ValueError):
            water_filling(np.array([1.0]), -1.0, 1.0)
        with self.assertRaises(ValueError):
            water_filling(np.ones((2, 2)), 1.0, 1.0)

    def test_weighted_water_filling_kkt_and_edge_cases(self) -> None:
        q = np.array([1.2, 0.8, 3.5, 0.5])
        beta = np.array([1.0, 2.0, 0.5, 1.5])
        total_power = 4.0
        sigma_sq = 1.0
        p = weighted_water_filling(q, beta, total_power, sigma_sq)

        self.assertTrue(np.all(p >= 0.0))
        self.assertAlmostEqual(float(np.sum(q * p)), total_power, places=11)

        # KKT: (q_k * p_k + q_k * sigma_sq) / beta_k equals 1/lambda for active users
        active = p > 0.0
        inv_lambdas = (q[active] * (p[active] + sigma_sq)) / beta[active]
        self.assertTrue(np.allclose(inv_lambdas, inv_lambdas[0]))
        if np.any(~active):
            inactive_thresholds = (q[~active] * sigma_sq) / beta[~active]
            self.assertTrue(np.all(inactive_thresholds >= inv_lambdas[0] - 1e-12))

        # Low-SNR cutoff drops expensive user
        p_low = weighted_water_filling(np.array([0.5, 10.0]), np.array([1.0, 1.0]), 0.5, 1.0)
        self.assertAlmostEqual(float(p_low[0]), 1.0)
        self.assertAlmostEqual(float(p_low[1]), 0.0)

        # Zero weight user gets zero power
        p_zero_w = weighted_water_filling(np.array([1.0, 1.0]), np.array([2.0, 0.0]), 3.0, 1.0)
        self.assertAlmostEqual(float(p_zero_w[0]), 3.0)
        self.assertAlmostEqual(float(p_zero_w[1]), 0.0)

        # Zero power / empty
        self.assertTrue(np.array_equal(weighted_water_filling(q, beta, 0.0, 1.0), np.zeros(4)))
        self.assertEqual(weighted_water_filling(np.array([]), np.array([]), 2.0, 1.0).shape, (0,))

        # Validation
        with self.assertRaises(ValueError):
            weighted_water_filling(np.array([0.0, 1.0]), np.array([1.0, 1.0]), 1.0, 1.0)
        with self.assertRaises(ValueError):
            weighted_water_filling(np.array([1.0, 1.0]), np.array([1.0, -0.1]), 1.0, 1.0)
        with self.assertRaises(ValueError):
            weighted_water_filling(np.array([1.0]), np.array([1.0, 1.0]), 1.0, 1.0)
        with self.assertRaises(ValueError):
            weighted_water_filling(q, beta, -1.0, 1.0)
        with self.assertRaises(ValueError):
            weighted_water_filling(q, beta, 1.0, 0.0)


if __name__ == "__main__":
    unittest.main()
