"""Phase-shifter quantization codebooks and helpers (Section VI)."""

import math

import numpy as np


def _validate_n_bits(n_bits: int) -> int:
    if isinstance(n_bits, bool) or not isinstance(n_bits, (int, np.integer)) or n_bits < 1:
        raise ValueError(f"n_bits must be an integer >= 1, got {n_bits}")
    return int(n_bits)


def phase_codebook(n_bits: int) -> np.ndarray:
    """
    Construct the finite-resolution unit-modulus phase shifter set F.

    F = {1, omega, omega^2, ..., omega^(2^b - 1)}, omega = exp(j * 2*pi / 2^b).
    """
    bits = _validate_n_bits(n_bits)
    n_ps = 1 << bits
    return np.exp(1j * (2.0 * np.pi / n_ps) * np.arange(n_ps, dtype=np.float64))


def quantize_phase(values: np.ndarray, n_bits: int) -> np.ndarray:
    """
    Quantize unit-normalized phases of complex values to the nearest point in F (Eq. 31).

    Zero entries map to 1 (codebook[0]), matching psi(0) = 1.
    """
    codebook = phase_codebook(n_bits)
    n_ps = codebook.size
    delta = 2.0 * np.pi / n_ps

    arr = np.asarray(values, dtype=np.complex128)
    angles = np.mod(np.angle(arr), 2.0 * np.pi)
    indices = np.floor(angles / delta + 0.5).astype(np.int64) % n_ps
    return codebook[indices]


def quantize_phase_scalar(value: complex, codebook: np.ndarray) -> complex:
    """Quantize a single complex scalar to the nearest point in a precomputed codebook."""
    if value == 0:
        return complex(codebook[0])

    n_ps = codebook.size
    angle = math.atan2(value.imag, value.real) % (2.0 * math.pi)
    idx = int(math.floor(angle * (n_ps / (2.0 * math.pi)) + 0.5)) % n_ps
    return complex(codebook[idx])
