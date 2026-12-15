import unittest

import numpy as np

from hbf.channel import generate_mimo_channel
from hbf.exact_realization import realize_fully_digital_beamformer
from hbf.mimo import (
    compute_spectral_efficiency,
    design_fully_digital_mimo,
    fully_digital_mimo_spectral_efficiency,
)


class TestExactRealization(unittest.TestCase):
    def test_full_rank_realization_prop2(self) -> None:
        rng = np.random.default_rng(10)
        v_fd = rng.standard_normal((16, 4)) + 1j * rng.standard_normal((16, 4))
        v_rf, v_d = realize_fully_digital_beamformer(v_fd)

        self.assertEqual(v_rf.shape, (16, 8))
        self.assertEqual(v_d.shape, (8, 4))
        self.assertTrue(np.allclose(np.abs(v_rf), 1.0))
        self.assertTrue(np.allclose(v_rf @ v_d, v_fd, atol=1e-12))

    def test_extra_rf_chains(self) -> None:
        rng = np.random.default_rng(11)
        v_fd = rng.standard_normal((12, 3)) + 1j * rng.standard_normal((12, 3))
        v_rf, v_d = realize_fully_digital_beamformer(v_fd, n_rf=9)

        self.assertEqual(v_rf.shape, (12, 9))
        self.assertEqual(v_d.shape, (9, 3))
        self.assertTrue(np.allclose(np.abs(v_rf), 1.0))
        self.assertTrue(np.allclose(v_rf @ v_d, v_fd, atol=1e-12))

    def test_zero_column_and_all_zero_matrix(self) -> None:
        rng = np.random.default_rng(12)
        v_fd = rng.standard_normal((8, 3)) + 1j * rng.standard_normal((8, 3))
        v_fd[:, 1] = 0.0
        v_rf, v_d = realize_fully_digital_beamformer(v_fd)
        self.assertTrue(np.allclose(np.abs(v_rf), 1.0))
        self.assertTrue(np.allclose(v_rf @ v_d, v_fd, atol=1e-12))

        v_zero = np.zeros((6, 3), dtype=np.complex128)
        v_rf_z, v_d_z = realize_fully_digital_beamformer(v_zero, n_rf=1)
        self.assertEqual(v_rf_z.shape, (6, 1))
        self.assertEqual(v_d_z.shape, (1, 3))
        self.assertTrue(np.allclose(np.abs(v_rf_z), 1.0))
        self.assertTrue(np.allclose(v_rf_z @ v_d_z, v_zero, atol=1e-12))

    def test_rank_deficient_realization_remark2(self) -> None:
        rng = np.random.default_rng(13)
        a_mat = rng.standard_normal((16, 2)) + 1j * rng.standard_normal((16, 2))
        b_mat = rng.standard_normal((2, 5)) + 1j * rng.standard_normal((2, 5))
        v_fd = a_mat @ b_mat
        v_rf, v_d = realize_fully_digital_beamformer(v_fd, n_rf=4)

        self.assertEqual(v_rf.shape, (16, 4))
        self.assertEqual(v_d.shape, (4, 5))
        self.assertTrue(np.allclose(np.abs(v_rf), 1.0))
        self.assertTrue(np.allclose(v_rf @ v_d, v_fd, atol=1e-12))

    def test_validation_errors(self) -> None:
        rng = np.random.default_rng(14)
        v_fd = rng.standard_normal((8, 3)) + 1j * rng.standard_normal((8, 3))
        with self.assertRaises(ValueError):
            realize_fully_digital_beamformer(v_fd, n_rf=5)
        with self.assertRaises(ValueError):
            realize_fully_digital_beamformer(np.ones(4))
        with self.assertRaises(ValueError):
            realize_fully_digital_beamformer(np.empty((0, 2)))
        with self.assertRaises(ValueError):
            realize_fully_digital_beamformer(v_fd, n_rf=0)

    def test_mimo_fully_digital_equivalence(self) -> None:
        rng = np.random.default_rng(42)
        channel = generate_mimo_channel(64, 16, 15, rng=rng)
        sigma_sq = 1.0
        n_streams = 6

        # Full 2 * N_s realization at 0 dB
        total_power = 1.0
        fd = design_fully_digital_mimo(channel.H, n_streams, total_power, sigma_sq)
        fd_rate = fully_digital_mimo_spectral_efficiency(channel.H, n_streams, total_power, sigma_sq)
        v_rf, v_d = realize_fully_digital_beamformer(fd.v_fd)
        w_rf, w_d = realize_fully_digital_beamformer(fd.w_fd)
        v_t = v_rf @ v_d
        w_t = w_rf @ w_d
        hb_rate = compute_spectral_efficiency(channel.H, v_t, w_t, sigma_sq)
        tx_power = float(np.real(np.trace(v_t @ v_t.conj().T)))

        self.assertAlmostEqual(hb_rate, fd_rate, places=10)
        self.assertAlmostEqual(tx_power, total_power, places=10)

        # Low-SNR (-25 dB) rank-deficient precoder realization via Remark 2
        low_power = 10.0 ** (-25.0 / 10.0)
        fd_low = design_fully_digital_mimo(channel.H, n_streams, low_power, sigma_sq)
        fd_low_rate = fully_digital_mimo_spectral_efficiency(channel.H, n_streams, low_power, sigma_sq)
        rank_v = int(np.linalg.matrix_rank(fd_low.v_fd))
        self.assertLess(rank_v, n_streams)
        v_rf_low, v_d_low = realize_fully_digital_beamformer(fd_low.v_fd, n_rf=2 * rank_v)
        w_rf_low, w_d_low = realize_fully_digital_beamformer(fd_low.w_fd)
        hb_low_rate = compute_spectral_efficiency(
            channel.H,
            v_rf_low @ v_d_low,
            w_rf_low @ w_d_low,
            sigma_sq,
        )
        self.assertAlmostEqual(hb_low_rate, fd_low_rate, places=10)


if __name__ == "__main__":
    unittest.main()
