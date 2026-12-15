import unittest

import numpy as np

from hbf.channel import generate_mimo_channel
from hbf.mimo import (
    FullyDigitalBeamformers,
    HybridBeamformers,
    compute_spectral_efficiency,
    design_digital_combiner,
    design_digital_precoder,
    design_exhaustive_mimo_beamformers,
    design_fully_digital_mimo,
    design_hybrid_beamformers,
    design_quantized_hybrid_beamformers,
    design_rf_beamformer,
    exhaustive_mimo_spectral_efficiency,
    fully_digital_mimo_spectral_efficiency,
    mimo_spectral_efficiency,
    quantized_mimo_spectral_efficiency,
)
from hbf.quantization import phase_codebook
from hbf.water_filling import water_filling


class TestMimo(unittest.TestCase):
    def setUp(self) -> None:
        self.rng = np.random.default_rng(42)
        self.channel = generate_mimo_channel(64, 16, 15, rng=self.rng)

    def test_design_rf_beamformer_improves_objective_and_preserves_input(self) -> None:
        H = self.channel.H
        f_1 = H.conj().T @ H
        f_1_copy = f_1.copy()
        gamma_sq = 1.0 / (64 * 6)
        sigma_sq = 1.0

        v_rf = design_rf_beamformer(f_1, n_rf=6, gamma_sq=gamma_sq, sigma_sq=sigma_sq, epsilon=1e-4)
        self.assertEqual(v_rf.shape, (64, 6))
        self.assertTrue(np.allclose(np.abs(v_rf), 1.0))
        self.assertTrue(np.array_equal(f_1, f_1_copy))

        def eq12_obj(v: np.ndarray) -> float:
            mat = np.eye(v.shape[1], dtype=np.complex128) + (gamma_sq / sigma_sq) * (v.conj().T @ f_1 @ v)
            return float(np.real(np.linalg.slogdet(0.5 * (mat + mat.conj().T))[1]) / np.log(2.0))

        v_init = np.ones((64, 6), dtype=np.complex128)
        self.assertGreater(eq12_obj(v_rf), eq12_obj(v_init))

    def test_design_rf_beamformer_edge_cases_and_validation(self) -> None:
        H = self.channel.H
        f_1 = H.conj().T @ H
        v_rf_single = design_rf_beamformer(f_1, n_rf=1, gamma_sq=0.1, sigma_sq=1.0)
        self.assertEqual(v_rf_single.shape, (64, 1))
        self.assertTrue(np.allclose(np.abs(v_rf_single), 1.0))

        v_rf_zero = design_rf_beamformer(np.zeros((8, 8), dtype=np.complex128), n_rf=2, gamma_sq=1.0, sigma_sq=1.0)
        self.assertEqual(v_rf_zero.shape, (8, 2))
        self.assertTrue(np.allclose(np.abs(v_rf_zero), 1.0))

        with self.assertRaises(ValueError):
            design_rf_beamformer(np.ones((4, 3)), n_rf=1, gamma_sq=1.0, sigma_sq=1.0)
        with self.assertRaises(ValueError):
            design_rf_beamformer(np.eye(4), n_rf=5, gamma_sq=1.0, sigma_sq=1.0)
        with self.assertRaises(ValueError):
            design_rf_beamformer(np.eye(4), n_rf=2, gamma_sq=-1.0, sigma_sq=1.0)
        with self.assertRaises(ValueError):
            design_rf_beamformer(np.eye(4), n_rf=2, gamma_sq=1.0, sigma_sq=0.0)
        with self.assertRaises(ValueError):
            design_rf_beamformer(np.eye(4), n_rf=2, gamma_sq=1.0, sigma_sq=1.0, epsilon=0.0)
        with self.assertRaises(ValueError):
            design_rf_beamformer(np.eye(4), n_rf=2, gamma_sq=1.0, sigma_sq=1.0, max_iters=0)

    def test_digital_precoder_power_constraint(self) -> None:
        H = self.channel.H
        v_rf = design_rf_beamformer(H.conj().T @ H, n_rf=6, gamma_sq=1.0 / (64 * 6), sigma_sq=1.0)
        total_power = 2.5
        v_d = design_digital_precoder(H, v_rf, n_streams=6, total_power=total_power, sigma_sq=1.0)
        v_t = v_rf @ v_d
        tx_power = float(np.real(np.trace(v_t @ v_t.conj().T)))
        self.assertAlmostEqual(tx_power, total_power, places=10)

    def test_hybrid_beamformers_and_capacity_bound(self) -> None:
        H = self.channel.H
        for snr_db in (-30, -20, -10, 0, 10):
            total_power = 10.0 ** (snr_db / 10.0)
            beamformers = design_hybrid_beamformers(H, n_streams=6, total_power=total_power, sigma_sq=1.0, epsilon=1e-4)
            self.assertIsInstance(beamformers, HybridBeamformers)
            self.assertEqual(beamformers.v_rf.shape, (64, 6))
            self.assertEqual(beamformers.v_d.shape, (6, 6))
            self.assertEqual(beamformers.w_rf.shape, (16, 6))
            self.assertEqual(beamformers.w_d.shape, (6, 6))
            self.assertTrue(np.allclose(np.abs(beamformers.v_rf), 1.0))
            self.assertTrue(np.allclose(np.abs(beamformers.w_rf), 1.0))

            tx_power = float(np.real(np.trace(beamformers.v_t @ beamformers.v_t.conj().T)))
            self.assertAlmostEqual(tx_power, total_power, places=9)

            rate = compute_spectral_efficiency(H, beamformers.v_t, beamformers.w_t, sigma_sq=1.0)
            fd_cap = fully_digital_mimo_spectral_efficiency(H, n_streams=6, total_power=total_power, sigma_sq=1.0)
            self.assertIsInstance(rate, float)
            self.assertTrue(np.isfinite(rate))
            self.assertGreaterEqual(rate, 0.0)
            self.assertLessEqual(rate, fd_cap + 1e-9)

        zero_combiner_rate = compute_spectral_efficiency(H, np.ones((64, 6)), np.zeros((16, 6)), sigma_sq=1.0)
        self.assertEqual(zero_combiner_rate, 0.0)

    def test_fully_digital_mimo_baseline(self) -> None:
        H = self.channel.H
        total_power = 3.0
        sigma_sq = 1.0
        fd = design_fully_digital_mimo(H, n_streams=6, total_power=total_power, sigma_sq=sigma_sq)
        self.assertIsInstance(fd, FullyDigitalBeamformers)
        self.assertEqual(fd.v_fd.shape, (64, 6))
        self.assertEqual(fd.w_fd.shape, (16, 6))

        tx_power = float(np.real(np.trace(fd.v_fd @ fd.v_fd.conj().T)))
        self.assertAlmostEqual(tx_power, total_power, places=10)

        _, s, _ = np.linalg.svd(H, full_matrices=False)
        expected_powers = water_filling(s[:6], total_power, sigma_sq)
        expected_rate = float(np.sum(np.log2(1.0 + ((s[:6] ** 2) / sigma_sq) * expected_powers)))
        actual_rate = fully_digital_mimo_spectral_efficiency(H, n_streams=6, total_power=total_power, sigma_sq=sigma_sq)
        self.assertAlmostEqual(actual_rate, expected_rate, places=10)

        with self.assertRaises(ValueError):
            design_fully_digital_mimo(np.ones(4), n_streams=1, total_power=1.0, sigma_sq=1.0)
        with self.assertRaises(ValueError):
            design_fully_digital_mimo(H, n_streams=17, total_power=1.0, sigma_sq=1.0)
        with self.assertRaises(ValueError):
            design_fully_digital_mimo(H, n_streams=6, total_power=-1.0, sigma_sq=1.0)
        with self.assertRaises(ValueError):
            design_fully_digital_mimo(H, n_streams=6, total_power=1.0, sigma_sq=0.0)

    def test_extra_rf_chains_section_iv_d(self) -> None:
        H = self.channel.H
        total_power = 1.0
        sigma_sq = 1.0
        bf = design_hybrid_beamformers(
            H,
            n_streams=4,
            total_power=total_power,
            sigma_sq=sigma_sq,
            n_rf_tx=6,
            n_rf_rx=5,
            epsilon=1e-4,
        )
        self.assertEqual(bf.v_rf.shape, (64, 6))
        self.assertEqual(bf.v_d.shape, (6, 4))
        self.assertEqual(bf.v_t.shape, (64, 4))
        self.assertEqual(bf.w_rf.shape, (16, 5))
        self.assertEqual(bf.w_d.shape, (5, 4))
        self.assertEqual(bf.w_t.shape, (16, 4))
        self.assertTrue(np.allclose(np.abs(bf.v_rf), 1.0))
        self.assertTrue(np.allclose(np.abs(bf.w_rf), 1.0))

        tx_power = float(np.real(np.trace(bf.v_t @ bf.v_t.conj().T)))
        self.assertAlmostEqual(tx_power, total_power, places=9)

        rate = compute_spectral_efficiency(H, bf.v_t, bf.w_t, sigma_sq)
        fd_cap = fully_digital_mimo_spectral_efficiency(H, n_streams=4, total_power=total_power, sigma_sq=sigma_sq)
        self.assertLessEqual(rate, fd_cap + 1e-9)

    def test_twice_streams_exact_dispatch_and_asymmetric(self) -> None:
        H = self.channel.H
        total_power = 1.0
        sigma_sq = 1.0

        # Both ends >= 2 * N_s: exact match to fully digital baseline
        bf_exact = design_hybrid_beamformers(
            H, n_streams=4, total_power=total_power, sigma_sq=sigma_sq, n_rf_tx=8, n_rf_rx=8
        )
        self.assertTrue(np.allclose(np.abs(bf_exact.v_rf), 1.0))
        self.assertTrue(np.allclose(np.abs(bf_exact.w_rf), 1.0))
        rate_exact = compute_spectral_efficiency(H, bf_exact.v_t, bf_exact.w_t, sigma_sq)
        rate_fd = fully_digital_mimo_spectral_efficiency(H, n_streams=4, total_power=total_power, sigma_sq=sigma_sq)
        self.assertAlmostEqual(rate_exact, rate_fd, places=10)

        # Asymmetric exact RX (n_rf_tx=4, n_rf_rx=8): achieves exact TX-only Eq. (9) rate
        bf_asym_rx = design_hybrid_beamformers(
            H, n_streams=4, total_power=total_power, sigma_sq=sigma_sq, n_rf_tx=4, n_rf_rx=8, epsilon=1e-4
        )
        rate_asym_rx = compute_spectral_efficiency(H, bf_asym_rx.v_t, bf_asym_rx.w_t, sigma_sq)
        h_vt = H @ bf_asym_rx.v_t
        tx_only_mat = np.eye(H.shape[0], dtype=np.complex128) + (1.0 / sigma_sq) * (h_vt @ h_vt.conj().T)
        _, logdet_tx = np.linalg.slogdet(0.5 * (tx_only_mat + tx_only_mat.conj().T))
        rate_tx_only = float(np.real(logdet_tx) / np.log(2.0))
        self.assertAlmostEqual(rate_asym_rx, rate_tx_only, places=10)

        # Asymmetric exact TX (n_rf_tx=8, n_rf_rx=4): exact FD precoder V_t
        bf_asym_tx = design_hybrid_beamformers(
            H, n_streams=4, total_power=total_power, sigma_sq=sigma_sq, n_rf_tx=8, n_rf_rx=4, epsilon=1e-4
        )
        fd = design_fully_digital_mimo(H, n_streams=4, total_power=total_power, sigma_sq=sigma_sq)
        self.assertTrue(np.allclose(bf_asym_tx.v_t, fd.v_fd, atol=1e-12))
        rate_asym_tx = compute_spectral_efficiency(H, bf_asym_tx.v_t, bf_asym_tx.w_t, sigma_sq)
        self.assertLessEqual(rate_asym_tx, rate_fd + 1e-9)

    def test_extra_rf_chains_improve_average_spectral_efficiency(self) -> None:
        rng = np.random.default_rng(123)
        channels = [generate_mimo_channel(64, 16, 15, rng=rng).H for _ in range(15)]
        rates_4 = np.mean([mimo_spectral_efficiency(H_i, 4, 1.0, 1.0, n_rf_tx=4, n_rf_rx=4, epsilon=1e-4) for H_i in channels])
        rates_6 = np.mean([mimo_spectral_efficiency(H_i, 4, 1.0, 1.0, n_rf_tx=6, n_rf_rx=6, epsilon=1e-4) for H_i in channels])
        rates_8 = np.mean([mimo_spectral_efficiency(H_i, 4, 1.0, 1.0, n_rf_tx=8, n_rf_rx=8, epsilon=1e-4) for H_i in channels])
        self.assertGreater(float(rates_6), float(rates_4))
        self.assertGreaterEqual(float(rates_8), float(rates_6))

    def _assert_in_codebook(self, matrix: np.ndarray, n_bits: int) -> None:
        codebook = phase_codebook(n_bits)
        distances = np.min(np.abs(matrix[..., None] - codebook[None, None, :]), axis=-1)
        self.assertTrue(np.all(distances < 1e-12))

    def test_rf_chain_count_validation(self) -> None:
        H = self.channel.H
        with self.assertRaises(ValueError):
            design_hybrid_beamformers(H, n_streams=4, total_power=1.0, sigma_sq=1.0, n_rf_tx=3)
        with self.assertRaises(ValueError):
            design_hybrid_beamformers(H, n_streams=4, total_power=1.0, sigma_sq=1.0, n_rf_tx=65)
        with self.assertRaises(ValueError):
            design_hybrid_beamformers(H, n_streams=4, total_power=1.0, sigma_sq=1.0, n_rf_rx=3)
        with self.assertRaises(ValueError):
            design_hybrid_beamformers(H, n_streams=4, total_power=1.0, sigma_sq=1.0, n_rf_rx=17)

    def test_finite_resolution_rf_beamformer(self) -> None:
        H = self.channel.H
        f_1 = H.conj().T @ H
        gamma_sq = 1.0 / (64 * 4)
        sigma_sq = 1.0

        for n_bits in (1, 2):
            v_rf = design_rf_beamformer(f_1, n_rf=4, gamma_sq=gamma_sq, sigma_sq=sigma_sq, epsilon=1e-4, n_bits=n_bits)
            self._assert_in_codebook(v_rf, n_bits)
            mat_init = np.eye(4, dtype=np.complex128) + (gamma_sq / sigma_sq) * (np.ones((4, 64)) @ f_1 @ np.ones((64, 4)))
            mat_opt = np.eye(4, dtype=np.complex128) + (gamma_sq / sigma_sq) * (v_rf.conj().T @ f_1 @ v_rf)
            obj_init = float(np.real(np.linalg.slogdet(0.5 * (mat_init + mat_init.conj().T))[1]) / np.log(2.0))
            obj_opt = float(np.real(np.linalg.slogdet(0.5 * (mat_opt + mat_opt.conj().T))[1]) / np.log(2.0))
            self.assertGreater(obj_opt, obj_init)

    def test_finite_resolution_hybrid_and_post_quantized(self) -> None:
        H = self.channel.H
        total_power = 1.0
        sigma_sq = 1.0
        fd_cap = fully_digital_mimo_spectral_efficiency(H, n_streams=4, total_power=total_power, sigma_sq=sigma_sq)

        # Even when n_rf >= 2 * n_streams, finite resolution must NOT use continuous Proposition 2
        for n_rf in (4, 6, 8):
            bf = design_hybrid_beamformers(
                H, n_streams=4, total_power=total_power, sigma_sq=sigma_sq,
                n_rf_tx=n_rf, n_rf_rx=n_rf, n_bits=1, epsilon=1e-4,
            )
            self._assert_in_codebook(bf.v_rf, 1)
            self._assert_in_codebook(bf.w_rf, 1)
            tx_power = float(np.real(np.trace(bf.v_t @ bf.v_t.conj().T)))
            self.assertAlmostEqual(tx_power, total_power, places=9)
            rate = compute_spectral_efficiency(H, bf.v_t, bf.w_t, sigma_sq)
            self.assertLessEqual(rate, fd_cap + 1e-9)

        bf_q = design_quantized_hybrid_beamformers(
            H, n_streams=4, total_power=total_power, sigma_sq=sigma_sq, n_bits=1, epsilon=1e-4
        )
        self._assert_in_codebook(bf_q.v_rf, 1)
        self._assert_in_codebook(bf_q.w_rf, 1)
        tx_power_q = float(np.real(np.trace(bf_q.v_t @ bf_q.v_t.conj().T)))
        self.assertAlmostEqual(tx_power_q, total_power, places=9)
        rate_q = quantized_mimo_spectral_efficiency(
            H, n_streams=4, total_power=total_power, sigma_sq=sigma_sq, n_bits=1, epsilon=1e-4
        )
        self.assertLessEqual(rate_q, fd_cap + 1e-9)

    def test_finite_resolution_fig4_ordering(self) -> None:
        rng = np.random.default_rng(321)
        channels = [generate_mimo_channel(64, 16, 15, rng=rng).H for _ in range(15)]
        mean_q1_4 = float(np.mean([
            quantized_mimo_spectral_efficiency(H_i, 4, 1.0, 1.0, n_bits=1, epsilon=1e-4)
            for H_i in channels
        ]))
        mean_d1_4 = float(np.mean([
            mimo_spectral_efficiency(H_i, 4, 1.0, 1.0, n_rf_tx=4, n_rf_rx=4, n_bits=1, epsilon=1e-4)
            for H_i in channels
        ]))
        mean_d1_5 = float(np.mean([
            mimo_spectral_efficiency(H_i, 4, 1.0, 1.0, n_rf_tx=5, n_rf_rx=5, n_bits=1, epsilon=1e-4)
            for H_i in channels
        ]))
        mean_d1_7 = float(np.mean([
            mimo_spectral_efficiency(H_i, 4, 1.0, 1.0, n_rf_tx=7, n_rf_rx=7, n_bits=1, epsilon=1e-4)
            for H_i in channels
        ]))
        mean_inf_4 = float(np.mean([
            mimo_spectral_efficiency(H_i, 4, 1.0, 1.0, n_rf_tx=4, n_rf_rx=4, epsilon=1e-4)
            for H_i in channels
        ]))
        mean_fd = float(np.mean([
            fully_digital_mimo_spectral_efficiency(H_i, 4, 1.0, 1.0)
            for H_i in channels
        ]))
        self.assertLess(mean_q1_4, mean_d1_4)
        self.assertLess(mean_d1_4, mean_d1_5)
        self.assertLess(mean_d1_5, mean_d1_7)
        self.assertLess(mean_d1_7, mean_inf_4)
        self.assertLessEqual(mean_inf_4, mean_fd + 1e-9)

    def test_mimo_validation(self) -> None:
        H = self.channel.H
        with self.assertRaises(ValueError):
            mimo_spectral_efficiency(H, n_streams=17, total_power=1.0, sigma_sq=1.0)
        with self.assertRaises(ValueError):
            mimo_spectral_efficiency(H, n_streams=6, total_power=-0.5, sigma_sq=1.0)
        with self.assertRaises(ValueError):
            mimo_spectral_efficiency(H, n_streams=6, total_power=1.0, sigma_sq=0.0)

    def test_exhaustive_search_optimality(self) -> None:
        rng = np.random.default_rng(77)

        def tx_eq9_rate(H_mat: np.ndarray, v_t: np.ndarray, sigma_sq: float) -> float:
            h_vt = H_mat @ v_t
            mat = np.eye(H_mat.shape[0], dtype=np.complex128) + (1.0 / sigma_sq) * (h_vt @ h_vt.conj().T)
            return float(np.real(np.linalg.slogdet(0.5 * (mat + mat.conj().T))[1]) / np.log(2.0))

        # 6x6 MIMO with n_rf=2, n_streams=2, b=1 and n_rf=1, n_streams=1, b=2
        H6 = generate_mimo_channel(6, 6, 10, rng=rng).H
        for n_s, n_b in ((2, 1), (1, 2)):
            bf_exh = design_exhaustive_mimo_beamformers(H6, n_streams=n_s, total_power=5.0, sigma_sq=1.0, n_bits=n_b)
            bf_prop = design_hybrid_beamformers(
                H6, n_streams=n_s, total_power=5.0, sigma_sq=1.0, n_rf_tx=n_s, n_rf_rx=n_s, n_bits=n_b, epsilon=1e-4
            )
            self._assert_in_codebook(bf_exh.v_rf, n_b)
            self._assert_in_codebook(bf_exh.w_rf, n_b)
            tx_power = float(np.real(np.trace(bf_exh.v_t @ bf_exh.v_t.conj().T)))
            self.assertAlmostEqual(tx_power, 5.0, places=9)
            self.assertGreaterEqual(tx_eq9_rate(H6, bf_exh.v_t, 1.0), tx_eq9_rate(H6, bf_prop.v_t, 1.0) - 1e-10)

            fd_cap = fully_digital_mimo_spectral_efficiency(H6, n_streams=n_s, total_power=5.0, sigma_sq=1.0)
            rate_exh = compute_spectral_efficiency(H6, bf_exh.v_t, bf_exh.w_t, 1.0)
            self.assertLessEqual(rate_exh, fd_cap + 1e-9)

            # Fixed TX: exhaustive RX must beat or tie Algorithm 1 RX
            w_d_prop_on_exh = design_digital_combiner(H6, bf_exh.v_t, bf_prop.w_rf, 1.0)
            self.assertGreaterEqual(
                rate_exh,
                compute_spectral_efficiency(H6, bf_exh.v_t, bf_prop.w_rf @ w_d_prop_on_exh, 1.0) - 1e-10,
            )

        # 10x10 Fig. 3 average ordering: Quantized-Proposed < Proposed(b=1) < Exhaustive
        rng_fig3 = np.random.default_rng(42)
        channels_10 = [generate_mimo_channel(10, 10, 15, rng=rng_fig3).H for _ in range(25)]
        r_q = float(np.mean([quantized_mimo_spectral_efficiency(H_i, 2, 10.0, 1.0, n_bits=1, epsilon=1e-4) for H_i in channels_10]))
        r_p = float(np.mean([mimo_spectral_efficiency(H_i, 2, 10.0, 1.0, 2, 2, n_bits=1, epsilon=1e-4) for H_i in channels_10]))
        r_e = float(np.mean([exhaustive_mimo_spectral_efficiency(H_i, 2, 10.0, 1.0, n_bits=1) for H_i in channels_10]))
        self.assertLess(r_q, r_p)
        self.assertLess(r_p, r_e)


if __name__ == "__main__":
    unittest.main()
