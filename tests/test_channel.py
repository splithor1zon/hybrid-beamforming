import unittest

import numpy as np

from hbf.channel import MimoChannel, MuMisoChannel, generate_mimo_channel, generate_mu_miso_channel, ula_array_response


class TestChannel(unittest.TestCase):
    def test_ula_array_response_properties(self) -> None:
        angles = np.array([0.0, np.pi / 6.0, -np.pi / 3.0])
        response = ula_array_response(n_antennas=8, angles=angles, antenna_spacing=0.5)
        self.assertEqual(response.shape, (8, 3))
        self.assertTrue(np.allclose(np.linalg.norm(response, axis=0), 1.0))
        # Broadside angle 0 has identical entries 1 / sqrt(N).
        self.assertTrue(np.allclose(response[:, 0], 1.0 / np.sqrt(8.0)))

    def test_ula_array_response_validation(self) -> None:
        with self.assertRaises(ValueError):
            ula_array_response(0, np.array([0.0]))
        with self.assertRaises(ValueError):
            ula_array_response(4, np.zeros((2, 2)))

    def test_generate_mimo_channel_shapes_and_seeding(self) -> None:
        ch1 = generate_mimo_channel(64, 16, 15, rng=np.random.default_rng(123))
        ch2 = generate_mimo_channel(64, 16, 15, rng=np.random.default_rng(123))

        self.assertIsInstance(ch1, MimoChannel)
        self.assertEqual(ch1.H.shape, (16, 64))
        self.assertEqual(ch1.gains.shape, (15,))
        self.assertEqual(ch1.a_t.shape, (64, 15))
        self.assertEqual(ch1.a_r.shape, (16, 15))
        self.assertTrue(np.array_equal(ch1.H, ch2.H))
        self.assertTrue(np.allclose(np.linalg.norm(ch1.a_t, axis=0), 1.0))
        self.assertTrue(np.allclose(np.linalg.norm(ch1.a_r, axis=0), 1.0))
        self.assertLessEqual(np.linalg.matrix_rank(ch1.H), 15)

    def test_generate_mimo_channel_frobenius_norm_expectation(self) -> None:
        rng = np.random.default_rng(7)
        frob_sq = [
            np.linalg.norm(generate_mimo_channel(64, 16, 15, rng=rng).H, "fro") ** 2
            for _ in range(500)
        ]
        mean_frob_sq = float(np.mean(frob_sq))
        self.assertLess(abs(mean_frob_sq - 1024.0) / 1024.0, 0.05)

    def test_generate_mimo_channel_validation(self) -> None:
        with self.assertRaises(ValueError):
            generate_mimo_channel(0, 4, 5)
        with self.assertRaises(ValueError):
            generate_mimo_channel(4, 0, 5)
        with self.assertRaises(ValueError):
            generate_mimo_channel(4, 4, 0)

    def test_generate_mu_miso_channel_properties(self) -> None:
        ch1 = generate_mu_miso_channel(64, 8, 15, rng=np.random.default_rng(101))
        ch2 = generate_mu_miso_channel(64, 8, 15, rng=np.random.default_rng(101))
        self.assertIsInstance(ch1, MuMisoChannel)
        self.assertEqual(ch1.H.shape, (8, 64))
        self.assertEqual(ch1.gains.shape, (8, 15))
        self.assertEqual(ch1.a_t.shape, (8, 64, 15))
        self.assertTrue(np.array_equal(ch1.H, ch2.H))
        self.assertTrue(np.allclose(np.linalg.norm(ch1.a_t, axis=1), 1.0))

        rng = np.random.default_rng(202)
        frob_sq = [
            np.linalg.norm(generate_mu_miso_channel(64, 8, 15, rng=rng).H, "fro") ** 2
            for _ in range(300)
        ]
        mean_frob_sq = float(np.mean(frob_sq))
        self.assertLess(abs(mean_frob_sq - 512.0) / 512.0, 0.05)

        with self.assertRaises(ValueError):
            generate_mu_miso_channel(0, 4, 5)
        with self.assertRaises(ValueError):
            generate_mu_miso_channel(16, 0, 5)
        with self.assertRaises(ValueError):
            generate_mu_miso_channel(16, 4, 0)


if __name__ == "__main__":
    unittest.main()
