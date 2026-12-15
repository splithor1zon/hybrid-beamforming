"""Channel models for large-scale MIMO hybrid beamforming."""

from dataclasses import dataclass
from typing import Optional

import numpy as np


@dataclass(frozen=True)
class MimoChannel:
    """Geometric narrowband MIMO channel realization (Eqs. 33-34)."""

    H: np.ndarray
    gains: np.ndarray
    a_t: np.ndarray
    a_r: np.ndarray


@dataclass(frozen=True)
class MuMisoChannel:
    """Geometric narrowband MU-MISO channel realization (M=1, Eqs. 33-34)."""

    H: np.ndarray
    gains: np.ndarray
    a_t: np.ndarray


def ula_array_response(
    n_antennas: int,
    angles: np.ndarray,
    antenna_spacing: float = 0.5,
) -> np.ndarray:
    """
    Compute uniform linear array (ULA) steering vectors (Eq. 34).

    Parameters
    ----------
    n_antennas : int
        Number of antenna elements (>= 1).
    angles : numpy.ndarray
        1D array of arrival or departure angles in radians.
    antenna_spacing : float
        Normalized antenna spacing (d / wavelength). Default is 0.5.

    Returns
    -------
    numpy.ndarray
        Array response matrix of shape (n_antennas, len(angles)).
    """
    if n_antennas < 1:
        raise ValueError(f"n_antennas must be >= 1, got {n_antennas}")

    angles_arr = np.asarray(angles, dtype=np.float64)
    if angles_arr.ndim != 1:
        raise ValueError(f"angles must be a 1D array, got shape {angles_arr.shape}")

    idx = np.arange(n_antennas, dtype=np.float64)[:, None]
    phase = 1j * 2.0 * np.pi * antenna_spacing * idx * np.sin(angles_arr)[None, :]
    return (1.0 / np.sqrt(n_antennas)) * np.exp(phase)


def generate_mimo_channel(
    n_tx: int,
    n_rx: int,
    n_paths: int,
    antenna_spacing: float = 0.5,
    rng: Optional[np.random.Generator] = None,
) -> MimoChannel:
    """
    Generate a narrowband geometric ULA MIMO channel matrix (Eqs. 33-34).

    Parameters
    ----------
    n_tx : int
        Number of transmit (BS) antennas (>= 1).
    n_rx : int
        Number of receive antennas (>= 1).
    n_paths : int
        Number of scatterer paths L (>= 1).
    antenna_spacing : float
        Normalized antenna spacing (d / wavelength). Default is 0.5.
    rng : numpy.random.Generator, optional
        Random generator for reproducible realizations.

    Returns
    -------
    MimoChannel
        Channel matrix H of shape (n_rx, n_tx), path gains, and array responses.
    """
    if n_tx < 1:
        raise ValueError(f"n_tx must be >= 1, got {n_tx}")
    if n_rx < 1:
        raise ValueError(f"n_rx must be >= 1, got {n_rx}")
    if n_paths < 1:
        raise ValueError(f"n_paths must be >= 1, got {n_paths}")

    generator = np.random.default_rng() if rng is None else rng
    phi_t = generator.uniform(0.0, 2.0 * np.pi, size=n_paths)
    phi_r = generator.uniform(0.0, 2.0 * np.pi, size=n_paths)
    gains = (generator.standard_normal(n_paths) + 1j * generator.standard_normal(n_paths)) / np.sqrt(2.0)

    a_t = ula_array_response(n_tx, phi_t, antenna_spacing)
    a_r = ula_array_response(n_rx, phi_r, antenna_spacing)
    H = np.sqrt(n_tx * n_rx / n_paths) * (a_r * gains[None, :]) @ a_t.conj().T
    return MimoChannel(H=H, gains=gains, a_t=a_t, a_r=a_r)


def generate_mu_miso_channel(
    n_tx: int,
    n_users: int,
    n_paths: int,
    antenna_spacing: float = 0.5,
    rng: Optional[np.random.Generator] = None,
) -> MuMisoChannel:
    """
    Generate a narrowband geometric ULA MU-MISO channel matrix (M=1, Eqs. 33-34).

    Parameters
    ----------
    n_tx : int
        Number of BS transmit antennas (>= 1).
    n_users : int
        Number of single-antenna users K (>= 1).
    n_paths : int
        Number of scatterer paths per user L (>= 1).
    antenna_spacing : float
        Normalized antenna spacing (d / wavelength). Default is 0.5.
    rng : numpy.random.Generator, optional
        Random generator for reproducible realizations.

    Returns
    -------
    MuMisoChannel
        Channel matrix H of shape (n_users, n_tx) where row k is h_k^H,
        path gains of shape (n_users, n_paths), and transmit array responses
        of shape (n_users, n_tx, n_paths).
    """
    if n_tx < 1:
        raise ValueError(f"n_tx must be >= 1, got {n_tx}")
    if n_users < 1:
        raise ValueError(f"n_users must be >= 1, got {n_users}")
    if n_paths < 1:
        raise ValueError(f"n_paths must be >= 1, got {n_paths}")

    generator = np.random.default_rng() if rng is None else rng
    H = np.zeros((n_users, n_tx), dtype=np.complex128)
    gains = np.zeros((n_users, n_paths), dtype=np.complex128)
    a_t = np.zeros((n_users, n_tx, n_paths), dtype=np.complex128)

    scale = np.sqrt(n_tx / n_paths)
    for k in range(n_users):
        phi_t = generator.uniform(0.0, 2.0 * np.pi, size=n_paths)
        gains[k] = (
            generator.standard_normal(n_paths) + 1j * generator.standard_normal(n_paths)
        ) / np.sqrt(2.0)
        a_t[k] = ula_array_response(n_tx, phi_t, antenna_spacing)
        H[k, :] = scale * (gains[k, :] @ a_t[k].conj().T)

    return MuMisoChannel(H=H, gains=gains, a_t=a_t)
