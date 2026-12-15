"""Exact hybrid realization of fully digital beamformers (Section III, Proposition 2 & Remark 2)."""

from typing import Optional, Tuple

import numpy as np


def _realize_columns_prop2(mat: np.ndarray, n_rf: int) -> Tuple[np.ndarray, np.ndarray]:
    """
    Construct (V_RF, V_D) such that V_RF @ V_D == mat using Eqs. (6)-(7).

    Requires n_rf >= 2 * mat.shape[1].
    """
    n_antennas, k_cols = mat.shape
    v_rf = np.ones((n_antennas, n_rf), dtype=np.complex128)
    v_d = np.zeros((n_rf, k_cols), dtype=np.complex128)

    for k in range(k_cols):
        col = mat[:, k]
        magnitudes = np.abs(col)
        v_max = float(np.max(magnitudes))
        if v_max == 0.0:
            continue

        phases = np.angle(col)
        delta = np.arccos(np.clip(magnitudes / (2.0 * v_max), 0.0, 1.0))
        v_rf[:, 2 * k] = np.exp(1j * (phases - delta))
        v_rf[:, 2 * k + 1] = np.exp(1j * (phases + delta))
        v_d[2 * k, k] = v_max
        v_d[2 * k + 1, k] = v_max

    return v_rf, v_d


def realize_fully_digital_beamformer(
    v_fd: np.ndarray,
    n_rf: Optional[int] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Realize a fully digital beamformer V_FD = V_RF @ V_D with unit-modulus V_RF.

    Implements Proposition 2 (Eqs. 6-7) when n_rf >= 2 * N_s, and Remark 2
    rank-deficient decomposition when 2 * rank(V_FD) <= n_rf < 2 * N_s.

    Parameters
    ----------
    v_fd : numpy.ndarray
        Target fully digital beamformer of shape (N, N_s).
    n_rf : int, optional
        Number of RF chains. Defaults to 2 * N_s.

    Returns
    -------
    (v_rf, v_d) : Tuple[numpy.ndarray, numpy.ndarray]
        Unit-modulus analog beamformer V_RF of shape (N, n_rf) and digital
        beamformer V_D of shape (n_rf, N_s) satisfying V_RF @ V_D == V_FD.
    """
    mat = np.asarray(v_fd, dtype=np.complex128)
    if mat.ndim != 2 or mat.shape[0] < 1 or mat.shape[1] < 1:
        raise ValueError(f"v_fd must be a non-empty 2D matrix, got shape {mat.shape}")

    n_antennas, n_streams = mat.shape
    target_n_rf = 2 * n_streams if n_rf is None else n_rf
    if target_n_rf < 1:
        raise ValueError(f"n_rf must be >= 1, got {target_n_rf}")

    if target_n_rf >= 2 * n_streams:
        return _realize_columns_prop2(mat, target_n_rf)

    u, s, vh = np.linalg.svd(mat, full_matrices=False)
    if s.size == 0 or s[0] == 0.0:
        return (
            np.ones((n_antennas, target_n_rf), dtype=np.complex128),
            np.zeros((target_n_rf, n_streams), dtype=np.complex128),
        )

    tol = max(mat.shape) * np.finfo(float).eps * float(s[0])
    rank = int(np.sum(s > tol))
    if target_n_rf < 2 * rank:
        raise ValueError(
            f"n_rf ({target_n_rf}) must be >= 2 * rank(v_fd) ({2 * rank}) for exact realization"
        )

    a_mat = u[:, :rank]
    b_mat = s[:rank, None] * vh[:rank, :]
    v_rf, v_d_prime = _realize_columns_prop2(a_mat, target_n_rf)
    v_d = v_d_prime @ b_mat
    return v_rf, v_d
