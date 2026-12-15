import unittest

import numpy as np

from hbf.quantization import phase_codebook, quantize_phase, quantize_phase_scalar


class TestQuantization(unittest.TestCase):
    def test_phase_codebook_values(self) -> None:
        cb1 = phase_codebook(1)
        self.assertEqual(cb1.shape, (2,))
        self.assertTrue(np.allclose(cb1, np.array([1.0 + 0.0j, -1.0 + 0.0j])))

        cb2 = phase_codebook(2)
        self.assertEqual(cb2.shape, (4,))
        self.assertTrue(np.allclose(cb2, np.array([1.0, 1.0j, -1.0, -1.0j])))

        cb3 = phase_codebook(3)
        self.assertEqual(cb3.shape, (8,))
        self.assertTrue(np.allclose(np.abs(cb3), 1.0))

    def test_quantize_phase_optimality_and_scalar_agreement(self) -> None:
        rng = np.random.default_rng(17)
        values = rng.standard_normal((8, 5)) + 1j * rng.standard_normal((8, 5))
        values[0, 0] = 0.0 + 0.0j

        for n_bits in (1, 2, 3, 4):
            codebook = phase_codebook(n_bits)
            quantized = quantize_phase(values, n_bits)
            self.assertEqual(quantized.shape, values.shape)
            self.assertEqual(quantized[0, 0], codebook[0])

            for i in range(values.shape[0]):
                for j in range(values.shape[1]):
                    z = complex(values[i, j])
                    q = complex(quantized[i, j])
                    self.assertEqual(q, quantize_phase_scalar(z, codebook))
                    self.assertTrue(np.min(np.abs(codebook - q)) < 1e-12)
                    best_re = max(float(np.real(np.conj(c) * z)) for c in codebook)
                    self.assertGreaterEqual(float(np.real(np.conj(q) * z)), best_re - 1e-12)

    def test_validation(self) -> None:
        for bad in (0, -1, True):
            with self.assertRaises(ValueError):
                phase_codebook(bad)  # type: ignore[arg-type]
            with self.assertRaises(ValueError):
                quantize_phase(np.array([1.0]), bad)  # type: ignore[arg-type]


if __name__ == "__main__":
    unittest.main()
