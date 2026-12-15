"""Multi-user MISO hybrid beamforming algorithms (Sections V & VI, Algorithm 3)."""

from dataclasses import dataclass
import math
from typing import Optional, Tuple

import numpy as np

from .exact_realization import realize_fully_digital_beamformer
from .quantization import phase_codebook, quantize_phase
from .water_filling import weighted_water_filling


@dataclass(frozen=True)
class MuMisoPrecoder:
    """Designed hybrid analog/digital precoder for downlink MU-MISO."""

    v_rf: np.ndarray
    v_d: np.ndarray

    @property
    def v_t(self) -> np.ndarray:
        """Overall hybrid precoder matrix V_t = V_RF @ V_D."""
        return self.v_rf @ self.v_d


def _resolve_weights(n_users: int, weights: Optional[np.ndarray]) -> np.ndarray:
    """Validate user priority weights or default to equal weights of 1.0."""
    if weights is None:
        return np.ones(n_users, dtype=np.float64)
    beta = np.asarray(weights, dtype=np.float64)
    if beta.ndim != 1 or beta.shape[0] != n_users:
        raise ValueError(f"weights must be 1D of length {n_users}, got shape {beta.shape}")
    if np.any(beta < 0.0) or not np.any(beta > 0.0):
        raise ValueError("weights must be non-negative with at least one positive weight")
    return beta


def compute_mu_miso_sum_rate(
    H: np.ndarray,
    v_t: np.ndarray,
    sigma_sq: float,
    weights: Optional[np.ndarray] = None,
) -> float:
    """
    Compute weighted sum rate for downlink MU-MISO in bits/s/Hz (Eq. 20).

    Parameters
    ----------
    H : numpy.ndarray
        Channel matrix of shape (K, N) with row k equal to h_k^H.
    v_t : numpy.ndarray
        Overall precoder matrix of shape (N, K).
    sigma_sq : float
        Noise variance (> 0).
    weights : numpy.ndarray, optional
        User priority weights beta_k of shape (K,). Defaults to all ones.

    Returns
    -------
    float
        Weighted sum rate sum_k beta_k * R_k.
    """
    if H.ndim != 2:
        raise ValueError(f"H must be 2D, got shape {H.shape}")
    if v_t.ndim != 2:
        raise ValueError(f"v_t must be 2D, got shape {v_t.shape}")
    n_users, n_tx = H.shape
    if v_t.shape != (n_tx, n_users):
        raise ValueError(f"v_t must have shape ({n_tx}, {n_users}), got {v_t.shape}")
    if sigma_sq <= 0.0:
        raise ValueError(f"sigma_sq must be > 0, got {sigma_sq}")

    beta = _resolve_weights(n_users, weights)
    eff = H @ v_t
    power_mat = np.abs(eff) ** 2
    signal = np.diag(power_mat)
    interference = np.sum(power_mat, axis=1) - signal
    rates = np.log2(1.0 + signal / (sigma_sq + interference))
    return float(np.sum(beta * rates))


def design_zf_digital_precoder(
    H: np.ndarray,
    v_rf: np.ndarray,
    total_power: float,
    sigma_sq: float,
    weights: Optional[np.ndarray] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Compute zero-forcing digital precoder with weighted water-filling (Eqs. 21-23).

    Returns
    -------
    (v_d, powers) : Tuple[numpy.ndarray, numpy.ndarray]
        Digital precoder V_D of shape (N_rf, K) and allocated received powers p_k.
    """
    if H.ndim != 2 or v_rf.ndim != 2:
        raise ValueError("H and v_rf must be 2D matrices")
    n_users, n_tx = H.shape
    if v_rf.shape[0] != n_tx or v_rf.shape[1] < n_users:
        raise ValueError(
            f"v_rf must have shape ({n_tx}, N_rf) with N_rf >= {n_users}, got {v_rf.shape}"
        )
    if total_power < 0.0:
        raise ValueError(f"total_power must be >= 0, got {total_power}")
    if sigma_sq <= 0.0:
        raise ValueError(f"sigma_sq must be > 0, got {sigma_sq}")

    beta = _resolve_weights(n_users, weights)
    h_eff = H @ v_rf
    gram = h_eff @ h_eff.conj().T
    try:
        v_d_tilde = h_eff.conj().T @ np.linalg.solve(gram, np.eye(n_users, dtype=np.complex128))
    except np.linalg.LinAlgError:
        v_d_tilde = np.linalg.pinv(h_eff)

    v_rf_vd_tilde = v_rf @ v_d_tilde
    q_diag = np.real(np.sum(v_rf_vd_tilde.conj() * v_rf_vd_tilde, axis=0))
    powers = weighted_water_filling(q_diag, beta, total_power, sigma_sq)
    v_d = v_d_tilde * np.sqrt(powers)[None, :]
    return v_d, powers


def design_fully_digital_zf_mu_miso(
    H: np.ndarray,
    total_power: float,
    sigma_sq: float,
    weights: Optional[np.ndarray] = None,
) -> np.ndarray:
    """
    Design optimal fully digital ZF precoder with weighted water-filling power allocation.
    """
    if H.ndim != 2:
        raise ValueError(f"H must be 2D, got shape {H.shape}")
    n_users, n_tx = H.shape
    if not (1 <= n_users <= n_tx):
        raise ValueError(f"n_users ({n_users}) must satisfy 1 <= K <= n_tx ({n_tx})")
    if total_power < 0.0:
        raise ValueError(f"total_power must be >= 0, got {total_power}")
    if sigma_sq <= 0.0:
        raise ValueError(f"sigma_sq must be > 0, got {sigma_sq}")

    beta = _resolve_weights(n_users, weights)
    gram = H @ H.conj().T
    try:
        gram_inv = np.linalg.solve(gram, np.eye(n_users, dtype=np.complex128))
        v_fd_tilde = H.conj().T @ gram_inv
    except np.linalg.LinAlgError:
        v_fd_tilde = np.linalg.pinv(H)
        gram_inv = v_fd_tilde.conj().T @ v_fd_tilde

    q_diag = np.real(np.diag(gram_inv))
    powers = weighted_water_filling(q_diag, beta, total_power, sigma_sq)
    return v_fd_tilde * np.sqrt(powers)[None, :]


def fully_digital_zf_mu_miso_sum_rate(
    H: np.ndarray,
    total_power: float,
    sigma_sq: float,
    weights: Optional[np.ndarray] = None,
) -> float:
    """Compute fully digital ZF weighted sum rate in bits/s/Hz."""
    v_fd = design_fully_digital_zf_mu_miso(H, total_power, sigma_sq, weights=weights)
    return compute_mu_miso_sum_rate(H, v_fd, sigma_sq, weights=weights)


def design_phase_matched_mu_miso(
    H: np.ndarray,
    total_power: float,
    sigma_sq: float,
    weights: Optional[np.ndarray] = None,
    n_bits: Optional[int] = None,
) -> MuMisoPrecoder:
    """
    Phase-matched hybrid ZF baseline [33] with N_rf = K.

    Sets each column of V_RF to the normalized conjugate phase of the
    corresponding user channel (optionally quantized to n_bits), then solves
    ZF + weighted water-filling for V_D.
    """
    if H.ndim != 2:
        raise ValueError(f"H must be 2D, got shape {H.shape}")
    n_users, n_tx = H.shape
    if not (1 <= n_users <= n_tx):
        raise ValueError(f"n_users ({n_users}) must satisfy 1 <= K <= n_tx ({n_tx})")
    if n_bits is not None:
        phase_codebook(n_bits)

    h_conj_t = H.conj().T
    mags = np.abs(h_conj_t)
    v_rf = np.where(mags > 0.0, h_conj_t / np.where(mags > 0.0, mags, 1.0), 1.0 + 0.0j)
    if n_bits is not None:
        v_rf = quantize_phase(v_rf, n_bits)

    v_d, _ = design_zf_digital_precoder(H, v_rf, total_power, sigma_sq, weights=weights)
    return MuMisoPrecoder(v_rf=v_rf, v_d=v_d)


def phase_matched_mu_miso_sum_rate(
    H: np.ndarray,
    total_power: float,
    sigma_sq: float,
    weights: Optional[np.ndarray] = None,
    n_bits: Optional[int] = None,
) -> float:
    """Compute weighted sum rate of the phase-matched hybrid ZF baseline [33]."""
    precoder = design_phase_matched_mu_miso(
        H=H,
        total_power=total_power,
        sigma_sq=sigma_sq,
        weights=weights,
        n_bits=n_bits,
    )
    return compute_mu_miso_sum_rate(H, precoder.v_t, sigma_sq, weights=weights)


def _initialize_feasible_v_rf(
    H: np.ndarray,
    n_rf: int,
    codebook: Optional[np.ndarray],
    rng: np.random.Generator,
) -> np.ndarray:
    """Draw a unit-modulus V_RF such that H @ V_RF has full row rank K."""
    n_users, n_tx = H.shape
    best_v_rf = None
    for _ in range(32):
        if codebook is not None:
            idx = rng.integers(0, codebook.size, size=(n_tx, n_rf))
            candidate = codebook[idx].astype(np.complex128, copy=True)
        else:
            phases = rng.uniform(0.0, 2.0 * np.pi, size=(n_tx, n_rf))
            candidate = np.exp(1j * phases)
        best_v_rf = candidate
        if np.linalg.matrix_rank(H @ candidate) == n_users:
            return candidate
    assert best_v_rf is not None
    return best_v_rf


def _solve_a_j_inv_h(a_j: np.ndarray, H: np.ndarray) -> np.ndarray:
    """Solve A_j @ X = H with pinv fallback if A_j is nearly singular."""
    try:
        return np.linalg.solve(a_j, H)
    except np.linalg.LinAlgError:
        return np.linalg.pinv(a_j) @ H


def _f_hat_objective(H: np.ndarray, v_rf: np.ndarray, powers: np.ndarray) -> float:
    """Compute f_hat(V_RF) = N * Tr(P * (H V_RF V_RF^H H^H)^{-1}) (Eq. 25)."""
    n_users, n_tx = H.shape
    h_v = H @ v_rf
    m_mat = h_v @ h_v.conj().T
    try:
        m_inv = np.linalg.solve(m_mat, np.eye(n_users, dtype=np.complex128))
    except np.linalg.LinAlgError:
        m_inv = np.linalg.pinv(m_mat)
    return float(n_tx * np.real(np.sum(powers * np.diag(m_inv))))


def _update_rf_precoder_alg3(
    H: np.ndarray,
    v_rf: np.ndarray,
    powers: np.ndarray,
    codebook: Optional[np.ndarray],
    epsilon: float,
    max_inner_iters: int,
) -> np.ndarray:
    """
    Minimize f_hat(V_RF) via coordinate descent (Algorithm 3 Steps 2-11).

    Uses the P^{-1/2}-free Sherman-Morrison formulation so zero-power users
    (p_k = 0) never cause division by zero, and uses corrected Appendix A/B
    expressions with O(N) incremental updates of w_B, w_D, q_B, q_D.
    """
    _, n_tx = H.shape
    n_rf = v_rf.shape[1]
    v_rf = v_rf.copy()
    last_obj = _f_hat_objective(H, v_rf, powers)

    for _ in range(max_inner_iters):
        for j in range(n_rf):
            v_rf_bar = np.delete(v_rf, j, axis=1)
            h_bar = H @ v_rf_bar
            a_j = h_bar @ h_bar.conj().T
            a_j_inv_h = _solve_a_j_inv_h(a_j, H)
            d_j = H.conj().T @ a_j_inv_h
            b_j = a_j_inv_h.conj().T @ (powers[:, None] * a_j_inv_h)

            v_col = v_rf[:, j]
            w_b = b_j @ v_col
            w_d = d_j @ v_col
            q_b = float(np.real(v_col.conj() @ w_b))
            q_d = float(np.real(v_col.conj() @ w_d))

            for i in range(n_tx):
                v_old = complex(v_col[i])
                eta_b = complex(w_b[i] - b_j[i, i] * v_old)
                eta_d = complex(w_d[i] - d_j[i, i] * v_old)
                zeta_b = max(0.0, q_b - 2.0 * float(np.real(np.conj(v_old) * eta_b)))
                zeta_d = max(0.0, q_d - 2.0 * float(np.real(np.conj(v_old) * eta_d)))
                a1 = zeta_b
                a2 = 1.0 + zeta_d

                if codebook is not None:
                    # Eq. (32): 1D exhaustive search over finite phase set F.
                    num = a1 + 2.0 * np.real(codebook.conj() * eta_b)
                    den = a2 + 2.0 * np.real(codebook.conj() * eta_d)
                    v_new = complex(codebook[int(np.argmax(num / den))])
                else:
                    # Eqs. (27)-(29) & corrected Appendix B: maximize g(theta) for v = exp(-j*theta).
                    c = a2 * eta_b - a1 * eta_d
                    abs_c = abs(c)
                    if abs_c <= 1e-15:
                        v_new = v_old
                    else:
                        z = float(np.imag(2.0 * np.conj(eta_b) * eta_d))
                        phi = math.atan2(c.imag, c.real)
                        asin_val = math.asin(max(-1.0, min(1.0, z / abs_c)))
                        theta1 = -phi + asin_val
                        theta2 = math.pi - phi - asin_val
                        v1 = complex(math.cos(theta1), -math.sin(theta1))
                        v2 = complex(math.cos(theta2), -math.sin(theta2))
                        g1 = (a1 + 2.0 * (v1.real * eta_b.real + v1.imag * eta_b.imag)) / (
                            a2 + 2.0 * (v1.real * eta_d.real + v1.imag * eta_d.imag)
                        )
                        g2 = (a1 + 2.0 * (v2.real * eta_b.real + v2.imag * eta_b.imag)) / (
                            a2 + 2.0 * (v2.real * eta_d.real + v2.imag * eta_d.imag)
                        )
                        v_new = v1 if g1 >= g2 else v2

                if v_new != v_old:
                    delta_v = v_new - v_old
                    v_col[i] = v_new
                    w_b += b_j[:, i] * delta_v
                    w_d += d_j[:, i] * delta_v
                    q_b = zeta_b + 2.0 * float(np.real(np.conj(v_new) * eta_b))
                    q_d = zeta_d + 2.0 * float(np.real(np.conj(v_new) * eta_d))

        obj = _f_hat_objective(H, v_rf, powers)
        if abs(obj - last_obj) / max(abs(obj), 1e-15) < epsilon:
            break
        last_obj = obj

    return v_rf


def design_mu_miso_precoder(
    H: np.ndarray,
    n_rf: int,
    total_power: float,
    sigma_sq: float,
    weights: Optional[np.ndarray] = None,
    n_bits: Optional[int] = None,
    epsilon: float = 1e-3,
    max_inner_iters: int = 100,
    max_outer_iters: int = 20,
    rng: Optional[np.random.Generator] = None,
) -> MuMisoPrecoder:
    """
    Design hybrid precoder for downlink MU-MISO (Algorithm 3 & Section VI).

    Uses exact Proposition 2 realization when n_bits is None and n_rf >= 2*K;
    otherwise runs Algorithm 3 for K < n_rf <= N (with Eq. 27-29 closed-form
    updates for infinite resolution or Eq. 32 1D search for finite resolution).
    """
    if H.ndim != 2:
        raise ValueError(f"H must be 2D, got shape {H.shape}")
    n_users, n_tx = H.shape
    if not (1 <= n_users < n_tx):
        raise ValueError(f"n_users ({n_users}) must satisfy 1 <= K < n_tx ({n_tx})")
    if not (n_users < n_rf <= n_tx):
        raise ValueError(f"n_rf must satisfy {n_users} < n_rf <= {n_tx}, got {n_rf}")
    if total_power < 0.0:
        raise ValueError(f"total_power must be >= 0, got {total_power}")
    if sigma_sq <= 0.0:
        raise ValueError(f"sigma_sq must be > 0, got {sigma_sq}")
    if epsilon <= 0.0:
        raise ValueError(f"epsilon must be > 0, got {epsilon}")
    if max_inner_iters < 1:
        raise ValueError(f"max_inner_iters must be >= 1, got {max_inner_iters}")
    if max_outer_iters < 1:
        raise ValueError(f"max_outer_iters must be >= 1, got {max_outer_iters}")

    beta = _resolve_weights(n_users, weights)
    codebook = None if n_bits is None else phase_codebook(n_bits)

    if codebook is None and n_rf >= 2 * n_users:
        v_fd = design_fully_digital_zf_mu_miso(H, total_power, sigma_sq, weights=beta)
        v_rf, v_d = realize_fully_digital_beamformer(v_fd, n_rf=n_rf)
        return MuMisoPrecoder(v_rf=v_rf, v_d=v_d)

    generator = np.random.default_rng() if rng is None else rng
    v_rf = _initialize_feasible_v_rf(H, n_rf, codebook, generator)
    powers = np.ones(n_users, dtype=np.float64)

    best_rate = -np.inf
    best_v_rf = v_rf.copy()
    best_v_d = np.zeros((n_rf, n_users), dtype=np.complex128)
    prev_rate = 0.0

    for outer_iter in range(1, max_outer_iters + 1):
        v_rf = _update_rf_precoder_alg3(H, v_rf, powers, codebook, epsilon, max_inner_iters)
        v_d, powers = design_zf_digital_precoder(H, v_rf, total_power, sigma_sq, weights=beta)
        rate = float(np.sum(beta * np.log2(1.0 + powers / sigma_sq)))

        if rate > best_rate:
            best_rate = rate
            best_v_rf = v_rf.copy()
            best_v_d = v_d.copy()

        if total_power == 0.0 or np.all(powers == 0.0):
            break
        if outer_iter > 1 and abs(rate - prev_rate) / max(abs(rate), 1e-15) < epsilon:
            break
        prev_rate = rate

    return MuMisoPrecoder(v_rf=best_v_rf, v_d=best_v_d)


def mu_miso_sum_rate(
    H: np.ndarray,
    n_rf: int,
    total_power: float,
    sigma_sq: float,
    weights: Optional[np.ndarray] = None,
    n_bits: Optional[int] = None,
    epsilon: float = 1e-3,
    max_inner_iters: int = 100,
    max_outer_iters: int = 20,
    rng: Optional[np.random.Generator] = None,
) -> float:
    """Run Algorithm 3 (or exact Proposition 2) and return weighted sum rate in bits/s/Hz."""
    precoder = design_mu_miso_precoder(
        H=H,
        n_rf=n_rf,
        total_power=total_power,
        sigma_sq=sigma_sq,
        weights=weights,
        n_bits=n_bits,
        epsilon=epsilon,
        max_inner_iters=max_inner_iters,
        max_outer_iters=max_outer_iters,
        rng=rng,
    )
    return compute_mu_miso_sum_rate(H, precoder.v_t, sigma_sq, weights=weights)


def design_quantized_mu_miso_precoder(
    H: np.ndarray,
    n_rf: int,
    total_power: float,
    sigma_sq: float,
    n_bits: int,
    weights: Optional[np.ndarray] = None,
    epsilon: float = 1e-3,
    max_inner_iters: int = 100,
    max_outer_iters: int = 20,
    rng: Optional[np.random.Generator] = None,
) -> MuMisoPrecoder:
    """
    Post-quantization MU-MISO baseline: design infinite-resolution V_RF via
    Algorithm 3, quantize V_RF to n_bits, and recompute ZF digital precoder V_D.
    """
    phase_codebook(n_bits)
    bf_inf = design_mu_miso_precoder(
        H=H,
        n_rf=n_rf,
        total_power=total_power,
        sigma_sq=sigma_sq,
        weights=weights,
        n_bits=None,
        epsilon=epsilon,
        max_inner_iters=max_inner_iters,
        max_outer_iters=max_outer_iters,
        rng=rng,
    )
    v_rf = quantize_phase(bf_inf.v_rf, n_bits)
    v_d, _ = design_zf_digital_precoder(H, v_rf, total_power, sigma_sq, weights=weights)
    return MuMisoPrecoder(v_rf=v_rf, v_d=v_d)


def quantized_mu_miso_sum_rate(
    H: np.ndarray,
    n_rf: int,
    total_power: float,
    sigma_sq: float,
    n_bits: int,
    weights: Optional[np.ndarray] = None,
    epsilon: float = 1e-3,
    max_inner_iters: int = 100,
    max_outer_iters: int = 20,
    rng: Optional[np.random.Generator] = None,
) -> float:
    """Compute weighted sum rate of the post-quantization MU-MISO baseline."""
    precoder = design_quantized_mu_miso_precoder(
        H=H,
        n_rf=n_rf,
        total_power=total_power,
        sigma_sq=sigma_sq,
        n_bits=n_bits,
        weights=weights,
        epsilon=epsilon,
        max_inner_iters=max_inner_iters,
        max_outer_iters=max_outer_iters,
        rng=rng,
    )
    return compute_mu_miso_sum_rate(H, precoder.v_t, sigma_sq, weights=weights)
