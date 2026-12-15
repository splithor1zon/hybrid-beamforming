"""Point-to-point MIMO hybrid beamforming algorithms (Algorithms 1 & 2)."""

from dataclasses import dataclass
import itertools
from typing import Optional

import numpy as np

from .exact_realization import realize_fully_digital_beamformer
from .quantization import phase_codebook, quantize_phase, quantize_phase_scalar
from .water_filling import water_filling


def _hermitian_part(matrix: np.ndarray) -> np.ndarray:
    """Symmetrize a square complex matrix to suppress numerical non-Hermiticity."""
    return 0.5 * (matrix + matrix.conj().T)


def _log2_det_hpd(matrix: np.ndarray) -> float:
    """Compute log2(det(matrix)) safely for a Hermitian positive-definite matrix."""
    _, logdet = np.linalg.slogdet(_hermitian_part(matrix))
    return float(np.real(logdet) / np.log(2.0))


def _hermitian_inv_sqrt(matrix: np.ndarray) -> np.ndarray:
    """Compute the inverse square root of a Hermitian positive semi-definite matrix."""
    herm = _hermitian_part(matrix)
    eigvals, eigvecs = np.linalg.eigh(herm)
    tol = max(herm.shape) * np.finfo(float).eps * max(float(eigvals[-1]), 1.0)
    inv_sqrt_eigvals = np.where(
        eigvals > tol,
        1.0 / np.sqrt(np.maximum(eigvals, tol)),
        0.0,
    )
    return (eigvecs * inv_sqrt_eigvals) @ eigvecs.conj().T


@dataclass(frozen=True)
class FullyDigitalBeamformers:
    """Optimal SVD + water-filling fully digital MIMO precoder and combiner."""

    v_fd: np.ndarray
    w_fd: np.ndarray


@dataclass(frozen=True)
class HybridBeamformers:
    """Designed analog and digital precoders and combiners for point-to-point MIMO."""

    v_rf: np.ndarray
    v_d: np.ndarray
    w_rf: np.ndarray
    w_d: np.ndarray

    @property
    def v_t(self) -> np.ndarray:
        """Overall hybrid precoder matrix V_t = V_RF @ V_D."""
        return self.v_rf @ self.v_d

    @property
    def w_t(self) -> np.ndarray:
        """Overall hybrid combiner matrix W_t = W_RF @ W_D."""
        return self.w_rf @ self.w_d


def design_rf_beamformer(
    F: np.ndarray,
    n_rf: int,
    gamma_sq: float,
    sigma_sq: float,
    epsilon: float = 1e-3,
    max_iters: int = 1000,
    n_bits: Optional[int] = None,
) -> np.ndarray:
    """
    Design unit-modulus analog RF beamformer via Algorithm 1 (Eqs. 12-14, Eq. 31).

    Parameters
    ----------
    F : numpy.ndarray
        Square Hermitian positive semi-definite matrix (F_1 or F_2).
    n_rf : int
        Number of RF chains (1 <= n_rf <= F.shape[0]).
    gamma_sq : float
        Squared amplitude scaling factor (>= 0).
    sigma_sq : float
        Noise variance (> 0).
    epsilon : float
        Relative objective convergence threshold (> 0). Default is 1e-3.
    max_iters : int
        Maximum outer coordinate-ascent iterations (>= 1). Default is 1000.
    n_bits : int, optional
        Finite phase-shifter resolution in bits (>= 1). None means infinite resolution.

    Returns
    -------
    numpy.ndarray
        Unit-modulus analog beamforming matrix of shape (F.shape[0], n_rf).
    """
    if F.ndim != 2 or F.shape[0] != F.shape[1]:
        raise ValueError(f"F must be a square 2D matrix, got shape {F.shape}")
    n_antennas = F.shape[0]
    if not (1 <= n_rf <= n_antennas):
        raise ValueError(f"n_rf must satisfy 1 <= n_rf <= {n_antennas}, got {n_rf}")
    if gamma_sq < 0.0:
        raise ValueError(f"gamma_sq must be >= 0, got {gamma_sq}")
    if sigma_sq <= 0.0:
        raise ValueError(f"sigma_sq must be > 0, got {sigma_sq}")
    if epsilon <= 0.0:
        raise ValueError(f"epsilon must be > 0, got {epsilon}")
    if max_iters < 1:
        raise ValueError(f"max_iters must be >= 1, got {max_iters}")

    codebook = None if n_bits is None else phase_codebook(n_bits)
    alpha = gamma_sq / sigma_sq
    v_rf = np.ones((n_antennas, n_rf), dtype=np.complex128)
    last_iter_obj = 0.0
    iter_obj = 0.0
    diff = np.inf
    iteration = 0

    while diff >= epsilon and iteration < max_iters:
        iteration += 1
        for j in range(n_rf):
            v_rf_j = np.delete(v_rf, j, axis=1)
            if n_rf == 1:
                g_j = alpha * F
            else:
                f_v_rf_j = F @ v_rf_j
                v_rf_j_h_f = v_rf_j.conj().T @ F
                c_j = np.eye(n_rf - 1, dtype=np.complex128) + alpha * (v_rf_j.conj().T @ f_v_rf_j)
                g_j = alpha * F - (alpha ** 2) * (f_v_rf_j @ np.linalg.solve(c_j, v_rf_j_h_f))

            g_j_no_diag = g_j.copy()
            np.fill_diagonal(g_j_no_diag, 0.0)
            # Sequential Gauss-Seidel updates guarantee non-decreasing objective (Eq. 14 / Eq. 31).
            for i in range(n_antennas):
                eta_ij = g_j_no_diag[i, :] @ v_rf[:, j]
                if codebook is not None:
                    v_rf[i, j] = quantize_phase_scalar(complex(eta_ij), codebook)
                elif eta_ij == 0:
                    v_rf[i, j] = 1.0
                else:
                    v_rf[i, j] = eta_ij / abs(eta_ij)

        last_iter_obj = iter_obj
        obj_mat = np.eye(n_rf, dtype=np.complex128) + alpha * (v_rf.conj().T @ (F @ v_rf))
        iter_obj = _log2_det_hpd(obj_mat)
        if abs(iter_obj) < 1e-15:
            diff = abs(iter_obj - last_iter_obj)
        else:
            diff = abs((iter_obj - last_iter_obj) / iter_obj)

    return v_rf


def design_digital_precoder(
    H: np.ndarray,
    v_rf: np.ndarray,
    n_streams: int,
    total_power: float,
    sigma_sq: float,
) -> np.ndarray:
    """
    Design optimal water-filling digital precoder for a fixed RF precoder (Eq. 11).

    Parameters
    ----------
    H : numpy.ndarray
        Channel matrix of shape (M, N).
    v_rf : numpy.ndarray
        Analog RF precoder of shape (N, N_rf).
    n_streams : int
        Number of data streams (1 <= n_streams <= v_rf.shape[1]).
    total_power : float
        Total transmit power budget P (>= 0).
    sigma_sq : float
        Noise variance (> 0).

    Returns
    -------
    numpy.ndarray
        Digital precoder matrix V_D of shape (v_rf.shape[1], n_streams).
    """
    if H.ndim != 2:
        raise ValueError(f"H must be 2D, got shape {H.shape}")
    if v_rf.ndim != 2:
        raise ValueError(f"v_rf must be 2D, got shape {v_rf.shape}")
    if H.shape[1] != v_rf.shape[0]:
        raise ValueError(f"H.shape[1] ({H.shape[1]}) must equal v_rf.shape[0] ({v_rf.shape[0]})")
    if not (1 <= n_streams <= v_rf.shape[1]):
        raise ValueError(f"n_streams must satisfy 1 <= n_streams <= {v_rf.shape[1]}, got {n_streams}")
    if total_power < 0.0:
        raise ValueError(f"total_power must be >= 0, got {total_power}")
    if sigma_sq <= 0.0:
        raise ValueError(f"sigma_sq must be > 0, got {sigma_sq}")

    h_eff = H @ v_rf
    q_inv_sqrt = _hermitian_inv_sqrt(v_rf.conj().T @ v_rf)
    _, s, vh = np.linalg.svd(h_eff @ q_inv_sqrt, full_matrices=False)
    u_e = vh.conj().T[:, :n_streams]
    powers = water_filling(s[:n_streams], total_power, sigma_sq)
    gamma_e = np.diag(np.sqrt(powers))
    return q_inv_sqrt @ u_e @ gamma_e


def design_digital_combiner(
    H: np.ndarray,
    v_t: np.ndarray,
    w_rf: np.ndarray,
    sigma_sq: float,
) -> np.ndarray:
    """
    Design MMSE digital combiner for fixed precoder and RF combiner (Eq. 17).

    Parameters
    ----------
    H : numpy.ndarray
        Channel matrix of shape (M, N).
    v_t : numpy.ndarray
        Hybrid precoder matrix of shape (N, N_s).
    w_rf : numpy.ndarray
        Analog RF combiner matrix of shape (M, N_rf).
    sigma_sq : float
        Noise variance (> 0).

    Returns
    -------
    numpy.ndarray
        Digital combiner matrix W_D of shape (N_rf, N_s).
    """
    if sigma_sq <= 0.0:
        raise ValueError(f"sigma_sq must be > 0, got {sigma_sq}")

    h_vt = H @ v_t
    wrf_h_hvt = w_rf.conj().T @ h_vt
    j_mat = wrf_h_hvt @ wrf_h_hvt.conj().T + sigma_sq * (w_rf.conj().T @ w_rf)
    w_d, _, _, _ = np.linalg.lstsq(j_mat, wrf_h_hvt, rcond=None)
    return w_d


def compute_spectral_efficiency(
    H: np.ndarray,
    v_t: np.ndarray,
    w_t: np.ndarray,
    sigma_sq: float,
) -> float:
    """
    Compute point-to-point MIMO spectral efficiency in bits/s/Hz (Eq. 8).

    Evaluates Eq. (8) via an orthonormal basis for the column space of W_t
    so rank-deficient combiners (e.g., when water-filling drops streams)
    remain numerically well-conditioned.
    """
    if sigma_sq <= 0.0:
        raise ValueError(f"sigma_sq must be > 0, got {sigma_sq}")

    u_w, s_w, _ = np.linalg.svd(w_t, full_matrices=False)
    if s_w.size == 0 or s_w[0] == 0.0:
        return 0.0

    w_tol = max(w_t.shape) * np.finfo(float).eps * float(s_w[0])
    u_w_active = u_w[:, s_w > w_tol]
    eff = u_w_active.conj().T @ (H @ v_t)
    rate_mat = np.eye(u_w_active.shape[1], dtype=np.complex128) + (1.0 / sigma_sq) * (eff @ eff.conj().T)
    return _log2_det_hpd(rate_mat)


def design_hybrid_beamformers(
    H: np.ndarray,
    n_streams: int,
    total_power: float,
    sigma_sq: float,
    n_rf_tx: Optional[int] = None,
    n_rf_rx: Optional[int] = None,
    n_bits: Optional[int] = None,
    epsilon: float = 1e-3,
    max_iters: int = 1000,
) -> HybridBeamformers:
    """
    Design hybrid precoders and combiners for point-to-point MIMO.

    Supports N_s <= N_rf < 2*N_s (or any N_rf under finite-resolution phase
    shifters) via Algorithm 2 (Sections IV-A-D, VI) and N_rf >= 2*N_s with
    infinite resolution via exact Proposition 2 realization (Section III).

    Parameters
    ----------
    H : numpy.ndarray
        Channel matrix of shape (M, N).
    n_streams : int
        Number of data streams N_s (1 <= n_streams <= min(M, N)).
    total_power : float
        Total transmit power budget P (>= 0).
    sigma_sq : float
        Noise variance (> 0).
    n_rf_tx : int, optional
        Number of transmit RF chains (n_streams <= n_rf_tx <= N). Defaults to n_streams.
    n_rf_rx : int, optional
        Number of receive RF chains (n_streams <= n_rf_rx <= M). Defaults to n_streams.
    n_bits : int, optional
        Finite phase-shifter resolution in bits (>= 1). None means infinite resolution.
    epsilon : float
        Algorithm 1 convergence threshold (> 0). Default is 1e-3.
    max_iters : int
        Maximum outer iterations for Algorithm 1 (>= 1). Default is 1000.

    Returns
    -------
    HybridBeamformers
        Designed (v_rf, v_d, w_rf, w_d).
    """
    if H.ndim != 2:
        raise ValueError(f"H must be 2D, got shape {H.shape}")
    n_rx, n_tx = H.shape
    max_streams = min(n_rx, n_tx)
    if not (1 <= n_streams <= max_streams):
        raise ValueError(f"n_streams must satisfy 1 <= n_streams <= {max_streams}, got {n_streams}")

    n_rf_t = n_streams if n_rf_tx is None else n_rf_tx
    n_rf_r = n_streams if n_rf_rx is None else n_rf_rx
    if not (n_streams <= n_rf_t <= n_tx):
        raise ValueError(f"n_rf_tx must satisfy {n_streams} <= n_rf_tx <= {n_tx}, got {n_rf_t}")
    if not (n_streams <= n_rf_r <= n_rx):
        raise ValueError(f"n_rf_rx must satisfy {n_streams} <= n_rf_rx <= {n_rx}, got {n_rf_r}")
    if n_bits is not None:
        phase_codebook(n_bits)

    if total_power < 0.0:
        raise ValueError(f"total_power must be >= 0, got {total_power}")
    if sigma_sq <= 0.0:
        raise ValueError(f"sigma_sq must be > 0, got {sigma_sq}")
    if epsilon <= 0.0:
        raise ValueError(f"epsilon must be > 0, got {epsilon}")
    if max_iters < 1:
        raise ValueError(f"max_iters must be >= 1, got {max_iters}")

    fd = None
    if n_bits is None and n_rf_t >= 2 * n_streams:
        fd = design_fully_digital_mimo(H, n_streams, total_power, sigma_sq)
        v_rf, v_d = realize_fully_digital_beamformer(fd.v_fd, n_rf=n_rf_t)
    else:
        gamma_sq = total_power / (n_tx * n_rf_t)
        f_1 = H.conj().T @ H
        v_rf = design_rf_beamformer(
            f_1, n_rf_t, gamma_sq, sigma_sq, epsilon=epsilon, max_iters=max_iters, n_bits=n_bits
        )
        v_d = design_digital_precoder(H, v_rf, n_streams, total_power, sigma_sq)
    v_t = v_rf @ v_d

    if n_bits is None and n_rf_r >= 2 * n_streams:
        if fd is not None:
            w_rf, w_d = realize_fully_digital_beamformer(fd.w_fd, n_rf=n_rf_r)
        else:
            h_vt = H @ v_t
            cov = h_vt @ h_vt.conj().T + sigma_sq * np.eye(n_rx, dtype=np.complex128)
            w_mmse = np.linalg.solve(cov, h_vt)
            w_rf, w_d = realize_fully_digital_beamformer(w_mmse, n_rf=n_rf_r)
    else:
        h_vt = H @ v_t
        f_2 = h_vt @ h_vt.conj().T
        w_rf = design_rf_beamformer(
            f_2, n_rf_r, 1.0 / n_rx, sigma_sq, epsilon=epsilon, max_iters=max_iters, n_bits=n_bits
        )
        w_d = design_digital_combiner(H, v_t, w_rf, sigma_sq)

    return HybridBeamformers(v_rf=v_rf, v_d=v_d, w_rf=w_rf, w_d=w_d)


def mimo_spectral_efficiency(
    H: np.ndarray,
    n_streams: int,
    total_power: float,
    sigma_sq: float,
    n_rf_tx: Optional[int] = None,
    n_rf_rx: Optional[int] = None,
    n_bits: Optional[int] = None,
    epsilon: float = 1e-3,
    max_iters: int = 1000,
) -> float:
    """
    Run Algorithm 2 (or exact realization for infinite-resolution N_rf >= 2*N_s)
    and return spectral efficiency in bits/s/Hz.
    """
    beamformers = design_hybrid_beamformers(
        H=H,
        n_streams=n_streams,
        total_power=total_power,
        sigma_sq=sigma_sq,
        n_rf_tx=n_rf_tx,
        n_rf_rx=n_rf_rx,
        n_bits=n_bits,
        epsilon=epsilon,
        max_iters=max_iters,
    )
    return compute_spectral_efficiency(H, beamformers.v_t, beamformers.w_t, sigma_sq)


def design_quantized_hybrid_beamformers(
    H: np.ndarray,
    n_streams: int,
    total_power: float,
    sigma_sq: float,
    n_bits: int,
    n_rf_tx: Optional[int] = None,
    n_rf_rx: Optional[int] = None,
    epsilon: float = 1e-3,
    max_iters: int = 1000,
) -> HybridBeamformers:
    """
    Post-quantization baseline: design infinite-resolution RF beamformers,
    quantize their phases to n_bits, and recompute digital precoder/combiner.
    """
    phase_codebook(n_bits)
    bf_inf = design_hybrid_beamformers(
        H=H,
        n_streams=n_streams,
        total_power=total_power,
        sigma_sq=sigma_sq,
        n_rf_tx=n_rf_tx,
        n_rf_rx=n_rf_rx,
        n_bits=None,
        epsilon=epsilon,
        max_iters=max_iters,
    )
    v_rf = quantize_phase(bf_inf.v_rf, n_bits)
    w_rf = quantize_phase(bf_inf.w_rf, n_bits)
    v_d = design_digital_precoder(H, v_rf, n_streams, total_power, sigma_sq)
    v_t = v_rf @ v_d
    w_d = design_digital_combiner(H, v_t, w_rf, sigma_sq)
    return HybridBeamformers(v_rf=v_rf, v_d=v_d, w_rf=w_rf, w_d=w_d)


def quantized_mimo_spectral_efficiency(
    H: np.ndarray,
    n_streams: int,
    total_power: float,
    sigma_sq: float,
    n_bits: int,
    n_rf_tx: Optional[int] = None,
    n_rf_rx: Optional[int] = None,
    epsilon: float = 1e-3,
    max_iters: int = 1000,
) -> float:
    """
    Compute spectral efficiency of the post-quantization MIMO baseline in bits/s/Hz.
    """
    beamformers = design_quantized_hybrid_beamformers(
        H=H,
        n_streams=n_streams,
        total_power=total_power,
        sigma_sq=sigma_sq,
        n_bits=n_bits,
        n_rf_tx=n_rf_tx,
        n_rf_rx=n_rf_rx,
        epsilon=epsilon,
        max_iters=max_iters,
    )
    return compute_spectral_efficiency(H, beamformers.v_t, beamformers.w_t, sigma_sq)


def design_fully_digital_mimo(
    H: np.ndarray,
    n_streams: int,
    total_power: float,
    sigma_sq: float,
) -> FullyDigitalBeamformers:
    """
    Design optimal SVD + water-filling fully digital precoder and combiner.

    Parameters
    ----------
    H : numpy.ndarray
        Channel matrix of shape (M, N).
    n_streams : int
        Number of data streams N_s (1 <= n_streams <= min(M, N)).
    total_power : float
        Total transmit power budget P (>= 0).
    sigma_sq : float
        Noise variance (> 0).

    Returns
    -------
    FullyDigitalBeamformers
        Optimal fully digital precoder V_FD and combiner W_FD.
    """
    if H.ndim != 2:
        raise ValueError(f"H must be 2D, got shape {H.shape}")
    max_streams = min(H.shape)
    if not (1 <= n_streams <= max_streams):
        raise ValueError(f"n_streams must satisfy 1 <= n_streams <= {max_streams}, got {n_streams}")
    if total_power < 0.0:
        raise ValueError(f"total_power must be >= 0, got {total_power}")
    if sigma_sq <= 0.0:
        raise ValueError(f"sigma_sq must be > 0, got {sigma_sq}")

    u, s, vh = np.linalg.svd(H, full_matrices=False)
    powers = water_filling(s[:n_streams], total_power, sigma_sq)
    v_fd = vh.conj().T[:, :n_streams] @ np.diag(np.sqrt(powers))
    w_fd = u[:, :n_streams]
    return FullyDigitalBeamformers(v_fd=v_fd, w_fd=w_fd)


def fully_digital_mimo_spectral_efficiency(
    H: np.ndarray,
    n_streams: int,
    total_power: float,
    sigma_sq: float,
) -> float:
    """
    Compute optimal fully digital MIMO spectral efficiency in bits/s/Hz.
    """
    beamformers = design_fully_digital_mimo(
        H=H,
        n_streams=n_streams,
        total_power=total_power,
        sigma_sq=sigma_sq,
    )
    return compute_spectral_efficiency(H, beamformers.v_fd, beamformers.w_fd, sigma_sq)


def _unique_phase_columns(n_antennas: int, n_bits: int) -> np.ndarray:
    """Enumerate unit-modulus columns in F^N up to per-column global phase."""
    codebook = phase_codebook(n_bits)
    if n_antennas == 1:
        return np.array([[codebook[0]]], dtype=np.complex128)
    n_ps = codebook.size
    n_cols = n_ps ** (n_antennas - 1)
    ints = np.arange(n_cols, dtype=np.int64)[:, None]
    powers = n_ps ** np.arange(n_antennas - 1, dtype=np.int64)[None, :]
    digits = (ints // powers) % n_ps
    cols = np.empty((n_antennas, n_cols), dtype=np.complex128)
    cols[0, :] = codebook[0]
    cols[1:, :] = codebook[digits.T]
    return cols


def _exhaustive_tx_rf(
    H: np.ndarray,
    n_rf: int,
    n_streams: int,
    total_power: float,
    sigma_sq: float,
    n_bits: int,
) -> np.ndarray:
    """Exhaustively find V_RF in F^{N x N_rf} maximizing TX Eq. (9) water-filling rate."""
    n_tx = H.shape[1]
    u_cols = _unique_phase_columns(n_tx, n_bits)
    if total_power == 0.0:
        return u_cols[:, :n_rf].copy()

    f_1 = H.conj().T @ H
    if n_rf == 1:
        g_diag = np.real(np.sum(u_cols.conj() * (f_1 @ u_cols), axis=0))
        return u_cols[:, [int(np.argmax(g_diag))]]

    if n_rf == 2 and n_streams <= 2:
        g_mat = u_cols.conj().T @ (f_1 @ u_cols)
        q_all = u_cols.conj().T @ u_cols
        ii, jj = np.triu_indices(u_cols.shape[1], k=1)
        q_pair = q_all[ii, jj]
        den = float(n_tx ** 2) - (q_pair.real ** 2 + q_pair.imag ** 2)
        diag = np.real(np.diag(g_mat))
        gab = g_mat[ii, jj]
        tr = (n_tx * (diag[ii] + diag[jj]) - 2.0 * np.real(np.conj(q_pair) * gab)) / den
        det = np.maximum(0.0, (diag[ii] * diag[jj] - (gab.real ** 2 + gab.imag ** 2)) / den)
        disc = np.sqrt(np.maximum(0.0, tr ** 2 - 4.0 * det))
        l1 = 0.5 * (tr + disc)
        l2 = np.maximum(0.0, 0.5 * (tr - disc))
        if n_streams == 1:
            rate = np.log2(1.0 + (total_power / sigma_sq) * l1)
        else:
            mu2 = 0.5 * (
                total_power + sigma_sq / np.maximum(l1, 1e-30) + sigma_sq / np.maximum(l2, 1e-30)
            )
            both = (l2 > 1e-15) & (mu2 > sigma_sq / np.maximum(l2, 1e-30))
            rate = np.where(
                both,
                np.log2(np.maximum(1e-30, (mu2 * l1 / sigma_sq) * (mu2 * l2 / sigma_sq))),
                np.log2(1.0 + (total_power / sigma_sq) * l1),
            )
        best = int(np.argmax(rate))
        return np.column_stack((u_cols[:, ii[best]], u_cols[:, jj[best]]))

    best_rate = -np.inf
    best_v_rf = u_cols[:, :n_rf].copy()
    for combo in itertools.combinations(range(u_cols.shape[1]), n_rf):
        v_rf = u_cols[:, combo]
        q_inv_sqrt = _hermitian_inv_sqrt(v_rf.conj().T @ v_rf)
        _, s, _ = np.linalg.svd((H @ v_rf) @ q_inv_sqrt, full_matrices=False)
        s_top = s[:n_streams]
        powers = water_filling(s_top, total_power, sigma_sq)
        rate = float(np.sum(np.log2(1.0 + ((s_top ** 2) / sigma_sq) * powers)))
        if rate > best_rate:
            best_rate = rate
            best_v_rf = v_rf
    return best_v_rf.copy()


def _exhaustive_rx_rf(
    f_2: np.ndarray,
    n_rf: int,
    sigma_sq: float,
    n_bits: int,
) -> np.ndarray:
    """Exhaustively find W_RF in F^{M x N_rf} maximizing Eq. (15a)."""
    n_rx = f_2.shape[0]
    u_cols = _unique_phase_columns(n_rx, n_bits)
    if n_rf == 1:
        g_diag = np.real(np.sum(u_cols.conj() * (f_2 @ u_cols), axis=0))
        return u_cols[:, [int(np.argmax(g_diag))]]

    if n_rf == 2:
        g_mat = u_cols.conj().T @ (f_2 @ u_cols)
        q_all = u_cols.conj().T @ u_cols
        ii, jj = np.triu_indices(u_cols.shape[1], k=1)
        q_pair = q_all[ii, jj]
        den = float(n_rx ** 2) - (q_pair.real ** 2 + q_pair.imag ** 2)
        diag = np.real(np.diag(g_mat))
        gab = g_mat[ii, jj]
        tr = (n_rx * (diag[ii] + diag[jj]) - 2.0 * np.real(np.conj(q_pair) * gab)) / den
        det = np.maximum(0.0, (diag[ii] * diag[jj] - (gab.real ** 2 + gab.imag ** 2)) / den)
        obj = 1.0 + tr / sigma_sq + det / (sigma_sq ** 2)
        best = int(np.argmax(obj))
        return np.column_stack((u_cols[:, ii[best]], u_cols[:, jj[best]]))

    best_obj = -np.inf
    best_w_rf = u_cols[:, :n_rf].copy()
    eye_rf = np.eye(n_rf, dtype=np.complex128)
    for combo in itertools.combinations(range(u_cols.shape[1]), n_rf):
        w_rf = u_cols[:, combo]
        q_inv_sqrt = _hermitian_inv_sqrt(w_rf.conj().T @ w_rf)
        inner = q_inv_sqrt @ (w_rf.conj().T @ f_2 @ w_rf) @ q_inv_sqrt
        obj = _log2_det_hpd(eye_rf + (1.0 / sigma_sq) * inner)
        if obj > best_obj:
            best_obj = obj
            best_w_rf = w_rf
    return best_w_rf.copy()


def design_exhaustive_mimo_beamformers(
    H: np.ndarray,
    n_streams: int,
    total_power: float,
    sigma_sq: float,
    n_bits: int,
    n_rf_tx: Optional[int] = None,
    n_rf_rx: Optional[int] = None,
) -> HybridBeamformers:
    """
    Design finite-resolution MIMO hybrid beamformers via exhaustive search over F.

    Maximizes exact TX Eq. (9) rate over V_RF in F^{N x N_rf} with water-filling V_D,
    then maximizes exact RX Eq. (15a) rate over W_RF in F^{M x N_rf} with MMSE W_D.
    Intended for small antenna/RF configurations (e.g., Paper Fig. 3).
    """
    if H.ndim != 2:
        raise ValueError(f"H must be 2D, got shape {H.shape}")
    n_rx, n_tx = H.shape
    max_streams = min(n_rx, n_tx)
    if not (1 <= n_streams <= max_streams):
        raise ValueError(f"n_streams must satisfy 1 <= n_streams <= {max_streams}, got {n_streams}")
    n_rf_t = n_streams if n_rf_tx is None else n_rf_tx
    n_rf_r = n_streams if n_rf_rx is None else n_rf_rx
    if not (n_streams <= n_rf_t <= n_tx):
        raise ValueError(f"n_rf_tx must satisfy {n_streams} <= n_rf_tx <= {n_tx}, got {n_rf_t}")
    if not (n_streams <= n_rf_r <= n_rx):
        raise ValueError(f"n_rf_rx must satisfy {n_streams} <= n_rf_rx <= {n_rx}, got {n_rf_r}")
    phase_codebook(n_bits)
    if total_power < 0.0:
        raise ValueError(f"total_power must be >= 0, got {total_power}")
    if sigma_sq <= 0.0:
        raise ValueError(f"sigma_sq must be > 0, got {sigma_sq}")

    v_rf = _exhaustive_tx_rf(H, n_rf_t, n_streams, total_power, sigma_sq, n_bits)
    v_d = design_digital_precoder(H, v_rf, n_streams, total_power, sigma_sq)
    v_t = v_rf @ v_d

    h_vt = H @ v_t
    f_2 = h_vt @ h_vt.conj().T
    w_rf = _exhaustive_rx_rf(f_2, n_rf_r, sigma_sq, n_bits)
    w_d = design_digital_combiner(H, v_t, w_rf, sigma_sq)
    return HybridBeamformers(v_rf=v_rf, v_d=v_d, w_rf=w_rf, w_d=w_d)


def exhaustive_mimo_spectral_efficiency(
    H: np.ndarray,
    n_streams: int,
    total_power: float,
    sigma_sq: float,
    n_bits: int,
    n_rf_tx: Optional[int] = None,
    n_rf_rx: Optional[int] = None,
) -> float:
    """
    Compute spectral efficiency of exhaustive-search finite-resolution MIMO in bits/s/Hz.
    """
    beamformers = design_exhaustive_mimo_beamformers(
        H=H,
        n_streams=n_streams,
        total_power=total_power,
        sigma_sq=sigma_sq,
        n_bits=n_bits,
        n_rf_tx=n_rf_tx,
        n_rf_rx=n_rf_rx,
    )
    return compute_spectral_efficiency(H, beamformers.v_t, beamformers.w_t, sigma_sq)
