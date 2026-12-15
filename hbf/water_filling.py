"""Water-filling power allocation algorithms."""

import numpy as np


def water_filling(
    singular_values: np.ndarray,
    total_power: float,
    sigma_sq: float,
) -> np.ndarray:
    """
    Closed-form KKT water-filling power allocation for parallel MIMO eigenchannels.

    Solves max_{p_i >= 0, sum p_i <= P} sum_i log2(1 + (s_i^2 / sigma_sq) * p_i).

    Parameters
    ----------
    singular_values : numpy.ndarray
        1D array of channel singular values.
    total_power : float
        Total transmit power budget P (>= 0).
    sigma_sq : float
        Noise variance sigma^2 (> 0).

    Returns
    -------
    numpy.ndarray
        Optimal non-negative power allocated to each eigenchannel.
    """
    if sigma_sq <= 0.0:
        raise ValueError(f"sigma_sq must be > 0, got {sigma_sq}")
    if total_power < 0.0:
        raise ValueError(f"total_power must be >= 0, got {total_power}")

    sv = np.asarray(singular_values, dtype=np.float64)
    if sv.ndim != 1:
        raise ValueError(f"singular_values must be a 1D array, got shape {sv.shape}")

    powers = np.zeros(sv.shape[0], dtype=np.float64)
    if total_power == 0.0 or sv.size == 0:
        return powers

    gains = (sv ** 2) / sigma_sq
    pos_idx = np.where(gains > 0.0)[0]
    if pos_idx.size == 0:
        return powers

    pos_idx = pos_idx[np.argsort(gains[pos_idx])[::-1]]
    inv_gains = 1.0 / gains[pos_idx]

    mu = 0.0
    active_count = pos_idx.size
    for k in range(pos_idx.size, 0, -1):
        mu = (total_power + np.sum(inv_gains[:k])) / k
        if mu > inv_gains[k - 1]:
            active_count = k
            break

    powers[pos_idx[:active_count]] = mu - inv_gains[:active_count]
    return powers


def weighted_water_filling(
    channel_costs: np.ndarray,
    weights: np.ndarray,
    total_power: float,
    sigma_sq: float,
) -> np.ndarray:
    """
    Closed-form KKT weighted water-filling for MU-MISO ZF precoding (Eqs. 22-23).

    Solves max_{p_k >= 0} sum_k beta_k * log2(1 + p_k / sigma_sq)
    subject to sum_k q_k * p_k <= P.

    Parameters
    ----------
    channel_costs : numpy.ndarray
        1D array of positive diagonal power-scaling factors q_k = Q_tilde[k, k].
    weights : numpy.ndarray
        1D array of non-negative user priority weights beta_k.
    total_power : float
        Total transmit power budget P (>= 0).
    sigma_sq : float
        Noise variance sigma^2 (> 0).

    Returns
    -------
    numpy.ndarray
        Optimal non-negative received power p_k for each user.
    """
    if sigma_sq <= 0.0:
        raise ValueError(f"sigma_sq must be > 0, got {sigma_sq}")
    if total_power < 0.0:
        raise ValueError(f"total_power must be >= 0, got {total_power}")

    q = np.asarray(channel_costs, dtype=np.float64)
    beta = np.asarray(weights, dtype=np.float64)
    if q.ndim != 1:
        raise ValueError(f"channel_costs must be a 1D array, got shape {q.shape}")
    if beta.ndim != 1 or beta.shape != q.shape:
        raise ValueError(f"weights must be 1D with shape {q.shape}, got {beta.shape}")
    if np.any(q <= 0.0):
        raise ValueError("All channel_costs entries must be > 0")
    if np.any(beta < 0.0):
        raise ValueError("All weights entries must be >= 0")

    powers = np.zeros(q.shape[0], dtype=np.float64)
    if total_power == 0.0 or q.size == 0:
        return powers

    active_idx = np.where(beta > 0.0)[0]
    if active_idx.size == 0:
        return powers

    thresholds = (q[active_idx] * sigma_sq) / beta[active_idx]
    order = np.argsort(thresholds)
    active_sorted = active_idx[order]
    q_sorted = q[active_sorted]
    beta_sorted = beta[active_sorted]
    thresholds_sorted = thresholds[order]

    inv_lambda = 0.0
    active_count = active_sorted.size
    for m in range(active_sorted.size, 0, -1):
        inv_lambda = (total_power + float(np.sum(q_sorted[:m] * sigma_sq))) / float(np.sum(beta_sorted[:m]))
        if inv_lambda > thresholds_sorted[m - 1]:
            active_count = m
            break

    x_alloc = beta_sorted[:active_count] * inv_lambda - q_sorted[:active_count] * sigma_sq
    powers[active_sorted[:active_count]] = x_alloc / q_sorted[:active_count]
    return powers
