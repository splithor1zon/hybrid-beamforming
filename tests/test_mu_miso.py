import math
import unittest

import numpy as np

from hbf.channel import generate_mu_miso_channel
from hbf.mu_miso import (
    MuMisoPrecoder,
    _f_hat_objective,
    _solve_a_j_inv_h,
    compute_mu_miso_sum_rate,
    design_fully_digital_zf_mu_miso,
    design_mu_miso_precoder,
    design_phase_matched_mu_miso,
    design_quantized_mu_miso_precoder,
    fully_digital_zf_mu_miso_sum_rate,
    mu_miso_sum_rate,
    phase_matched_mu_miso_sum_rate,
    quantized_mu_miso_sum_rate,
)
from hbf.quantization import phase_codebook


class TestMuMiso(unittest.TestCase):
    def setUp(self) -> None:
        self.rng = np.random.default_rng(77)
        self.channel = generate_mu_miso_channel(n_tx=32, n_users=4, n_paths=15, rng=self.rng)

    def _assert_in_codebook(self, matrix: np.ndarray, n_bits: int) -> None:
        codebook = phase_codebook(n_bits)
        distances = np.min(np.abs(matrix[..., None] - codebook[None, None, :]), axis=-1)
        self.assertTrue(np.all(distances < 1e-12))

    def test_compute_mu_miso_sum_rate_analytical_and_weighted(self) -> None:
        H = np.array([[1.0, 0.0], [0.0, 2.0]], dtype=np.complex128)
        v_t = np.array([[1.0, 0.0], [0.0, 1.0]], dtype=np.complex128)
        weights = np.array([1.0, 2.0])
        rate = compute_mu_miso_sum_rate(H, v_t, sigma_sq=1.0, weights=weights)
        expected = 1.0 * np.log2(1.0 + 1.0) + 2.0 * np.log2(1.0 + 4.0)
        self.assertAlmostEqual(rate, float(expected), places=12)

        # Interference case
        v_interf = np.array([[1.0, 1.0], [0.0, 1.0]], dtype=np.complex128)
        rate_i = compute_mu_miso_sum_rate(H, v_interf, sigma_sq=1.0)
        # User 0: signal=|1|^2=1, interf=|1|^2=1 -> log2(1 + 1/(1+1))
        # User 1: signal=|2|^2=4, interf=0 -> log2(1 + 4/1)
        expected_i = np.log2(1.5) + np.log2(5.0)
        self.assertAlmostEqual(rate_i, float(expected_i), places=12)

    def test_single_coordinate_closed_form_matches_dense_grid_search(self) -> None:
        rng = np.random.default_rng(55)
        ch = generate_mu_miso_channel(n_tx=16, n_users=3, n_paths=10, rng=rng)
        H = ch.H
        n_rf = 4
        powers = np.array([1.5, 0.7, 2.2])
        v_rf = np.exp(1j * rng.uniform(0.0, 2.0 * np.pi, size=(16, n_rf)))

        j = 1
        i = 5
        v_rf_bar = np.delete(v_rf, j, axis=1)
        h_bar = H @ v_rf_bar
        a_j = h_bar @ h_bar.conj().T
        a_j_inv_h = _solve_a_j_inv_h(a_j, H)
        d_j = H.conj().T @ a_j_inv_h
        b_j = a_j_inv_h.conj().T @ (powers[:, None] * a_j_inv_h)

        v_col = v_rf[:, j].copy()
        w_b = b_j @ v_col
        w_d = d_j @ v_col
        q_b = float(np.real(v_col.conj() @ w_b))
        q_d = float(np.real(v_col.conj() @ w_d))
        v_old = complex(v_col[i])
        eta_b = complex(w_b[i] - b_j[i, i] * v_old)
        eta_d = complex(w_d[i] - d_j[i, i] * v_old)
        zeta_b = q_b - 2.0 * float(np.real(np.conj(v_old) * eta_b))
        zeta_d = q_d - 2.0 * float(np.real(np.conj(v_old) * eta_d))
        a1 = zeta_b
        a2 = 1.0 + zeta_d

        c = a2 * eta_b - a1 * eta_d
        z = float(np.imag(2.0 * np.conj(eta_b) * eta_d))
        phi = math.atan2(c.imag, c.real)
        asin_val = math.asin(max(-1.0, min(1.0, z / abs(c))))
        theta1 = -phi + asin_val
        theta2 = math.pi - phi - asin_val
        v1 = complex(math.cos(theta1), -math.sin(theta1))
        v2 = complex(math.cos(theta2), -math.sin(theta2))
        g1 = (a1 + 2.0 * float(np.real(np.conj(v1) * eta_b))) / (a2 + 2.0 * float(np.real(np.conj(v1) * eta_d)))
        g2 = (a1 + 2.0 * float(np.real(np.conj(v2) * eta_b))) / (a2 + 2.0 * float(np.real(np.conj(v2) * eta_d)))
        v_closed = v1 if g1 >= g2 else v2

        v_test = v_rf.copy()
        v_test[i, j] = v_closed
        f_closed = _f_hat_objective(H, v_test, powers)

        thetas = np.linspace(0.0, 2.0 * np.pi, 2000, endpoint=False)
        grid_vals = []
        for th in thetas:
            v_test[i, j] = np.exp(-1j * th)
            grid_vals.append(_f_hat_objective(H, v_test, powers))
        f_grid_min = float(np.min(grid_vals))

        self.assertLessEqual(f_closed, f_grid_min + 1e-6)

    def test_fully_digital_zf_mu_miso(self) -> None:
        H = self.channel.H
        total_power = 4.0
        sigma_sq = 1.0
        v_fd = design_fully_digital_zf_mu_miso(H, total_power, sigma_sq)
        self.assertEqual(v_fd.shape, (32, 4))

        eff = H @ v_fd
        off_diag = eff - np.diag(np.diag(eff))
        self.assertTrue(np.allclose(off_diag, 0.0, atol=1e-10))
        tx_power = float(np.real(np.trace(v_fd @ v_fd.conj().T)))
        self.assertAlmostEqual(tx_power, total_power, places=10)

    def test_algorithm3_infinite_finite_exact_and_low_snr(self) -> None:
        H = self.channel.H
        sigma_sq = 1.0

        # Infinite resolution (N_rf = K + 1 = 5), including low SNR where some p_k == 0
        for snr_db in (-20, -10, 0, 10):
            total_power = 4.0 * (10.0 ** (snr_db / 10.0))
            fd_rate = fully_digital_zf_mu_miso_sum_rate(H, total_power, sigma_sq)
            bf = design_mu_miso_precoder(
                H, n_rf=5, total_power=total_power, sigma_sq=sigma_sq, epsilon=1e-4, rng=np.random.default_rng(1)
            )
            self.assertIsInstance(bf, MuMisoPrecoder)
            self.assertEqual(bf.v_rf.shape, (32, 5))
            self.assertEqual(bf.v_d.shape, (5, 4))
            self.assertTrue(np.allclose(np.abs(bf.v_rf), 1.0))
            eff = H @ bf.v_t
            self.assertTrue(np.allclose(eff - np.diag(np.diag(eff)), 0.0, atol=1e-9))
            tx_power = float(np.real(np.trace(bf.v_t @ bf.v_t.conj().T)))
            self.assertAlmostEqual(tx_power, total_power, places=9)

            rate = compute_mu_miso_sum_rate(H, bf.v_t, sigma_sq)
            self.assertTrue(np.isfinite(rate))
            self.assertGreaterEqual(rate, 0.0)
            self.assertLessEqual(rate, fd_rate + 1e-9)

        # Finite resolution (b=1 and b=2)
        total_power = 4.0
        fd_rate = fully_digital_zf_mu_miso_sum_rate(H, total_power, sigma_sq)
        for n_bits in (1, 2):
            bf_fin = design_mu_miso_precoder(
                H, n_rf=5, total_power=total_power, sigma_sq=sigma_sq, n_bits=n_bits, epsilon=1e-4, rng=np.random.default_rng(2)
            )
            self._assert_in_codebook(bf_fin.v_rf, n_bits)
            eff = H @ bf_fin.v_t
            self.assertTrue(np.allclose(eff - np.diag(np.diag(eff)), 0.0, atol=1e-9))
            tx_power = float(np.real(np.trace(bf_fin.v_t @ bf_fin.v_t.conj().T)))
            self.assertAlmostEqual(tx_power, total_power, places=9)
            rate_fin = compute_mu_miso_sum_rate(H, bf_fin.v_t, sigma_sq)
            self.assertLessEqual(rate_fin, fd_rate + 1e-9)

        # Exact Proposition 2 dispatch when n_bits is None and n_rf >= 2*K
        weights = np.array([1.0, 2.0, 0.5, 1.5])
        fd_w_rate = fully_digital_zf_mu_miso_sum_rate(H, total_power, sigma_sq, weights=weights)
        hb_exact_rate = mu_miso_sum_rate(H, n_rf=8, total_power=total_power, sigma_sq=sigma_sq, weights=weights)
        self.assertAlmostEqual(hb_exact_rate, fd_w_rate, places=10)

        # n_bits=1 with n_rf=2*K must still use finite-resolution codebook (not Proposition 2)
        bf_fin_2k = design_mu_miso_precoder(
            H, n_rf=8, total_power=total_power, sigma_sq=sigma_sq, n_bits=1, rng=np.random.default_rng(3)
        )
        self._assert_in_codebook(bf_fin_2k.v_rf, 1)

    def test_baselines_phase_matched_and_quantized(self) -> None:
        H = self.channel.H
        total_power = 4.0
        sigma_sq = 1.0
        fd_rate = fully_digital_zf_mu_miso_sum_rate(H, total_power, sigma_sq)

        bf_pm = design_phase_matched_mu_miso(H, total_power, sigma_sq)
        self.assertEqual(bf_pm.v_rf.shape, (32, 4))
        self.assertTrue(np.allclose(np.abs(bf_pm.v_rf), 1.0))
        self.assertLessEqual(phase_matched_mu_miso_sum_rate(H, total_power, sigma_sq), fd_rate + 1e-9)

        bf_pm_q = design_phase_matched_mu_miso(H, total_power, sigma_sq, n_bits=1)
        self._assert_in_codebook(bf_pm_q.v_rf, 1)

        bf_q = design_quantized_mu_miso_precoder(
            H, n_rf=5, total_power=total_power, sigma_sq=sigma_sq, n_bits=1, rng=np.random.default_rng(4)
        )
        self._assert_in_codebook(bf_q.v_rf, 1)
        rate_q = quantized_mu_miso_sum_rate(
            H, n_rf=5, total_power=total_power, sigma_sq=sigma_sq, n_bits=1, rng=np.random.default_rng(4)
        )
        self.assertLessEqual(rate_q, fd_rate + 1e-9)

    def test_validation(self) -> None:
        H = self.channel.H
        with self.assertRaises(ValueError):
            design_mu_miso_precoder(H, n_rf=4, total_power=1.0, sigma_sq=1.0)
        with self.assertRaises(ValueError):
            design_mu_miso_precoder(H, n_rf=33, total_power=1.0, sigma_sq=1.0)
        with self.assertRaises(ValueError):
            design_mu_miso_precoder(H, n_rf=5, total_power=-1.0, sigma_sq=1.0)
        with self.assertRaises(ValueError):
            design_mu_miso_precoder(H, n_rf=5, total_power=1.0, sigma_sq=0.0)
        with self.assertRaises(ValueError):
            design_mu_miso_precoder(H, n_rf=5, total_power=1.0, sigma_sq=1.0, weights=np.array([0.0, 0.0, 0.0, 0.0]))
        with self.assertRaises(ValueError):
            design_mu_miso_precoder(H, n_rf=5, total_power=1.0, sigma_sq=1.0, weights=np.array([1.0, 1.0]))


if __name__ == "__main__":
    unittest.main()
