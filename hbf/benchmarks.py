"""Paired-channel benchmark runners reproducing Paper Figs. 2-6 (Sohrabi & Yu, 2016)."""

from typing import Callable, Dict, Optional, Sequence

import numpy as np

from .channel import generate_mimo_channel, generate_mu_miso_channel
from .mimo import (
    exhaustive_mimo_spectral_efficiency,
    fully_digital_mimo_spectral_efficiency,
    mimo_spectral_efficiency,
    quantized_mimo_spectral_efficiency,
)
from .mu_miso import (
    fully_digital_zf_mu_miso_sum_rate,
    mu_miso_sum_rate,
    phase_matched_mu_miso_sum_rate,
    quantized_mu_miso_sum_rate,
)
from .simulation import ComparisonResult

Evaluator = Callable[[np.ndarray, float, np.random.Generator], float]


def _validate_benchmark_args(num_trials: int, epsilon: float, snr_db: np.ndarray) -> None:
    if num_trials < 1:
        raise ValueError(f"num_trials must be >= 1, got {num_trials}")
    if epsilon <= 0.0:
        raise ValueError(f"epsilon must be > 0, got {epsilon}")
    if snr_db.ndim != 1 or snr_db.size < 1:
        raise ValueError("snr_db_values must be a non-empty 1D sequence")


def _run_paired_comparison(
    channels: Sequence[np.ndarray],
    snr_db: np.ndarray,
    evaluators: Dict[str, Evaluator],
    title: str,
    ylabel: str,
    seed: Optional[int],
    verbose: bool,
) -> ComparisonResult:
    """Evaluate multiple methods on the exact same channel realizations across SNR."""
    num_trials = len(channels)
    curves = {name: np.zeros(snr_db.shape, dtype=np.float64) for name in evaluators}
    root_rng = np.random.default_rng(seed)
    trial_seeds = root_rng.integers(0, 2**63 - 1, size=num_trials, dtype=np.int64)

    for s_idx, snr in enumerate(snr_db):
        total_power = 10.0 ** (float(snr) / 10.0)
        for name, fn in evaluators.items():
            acc = 0.0
            for t_idx, H in enumerate(channels):
                acc += fn(H, total_power, np.random.default_rng(int(trial_seeds[t_idx])))
            curves[name][s_idx] = acc / num_trials
        if verbose:
            summary = " | ".join(f"{name}={curves[name][s_idx]:.2f}" for name in evaluators)
            print(f"{snr:g}dB: {summary}")

    return ComparisonResult(snr_db=snr_db, curves=curves, title=title, ylabel=ylabel)


def run_fig2(
    num_trials: int = 100,
    snr_db_values: Optional[Sequence[float]] = None,
    epsilon: float = 1e-4,
    seed: Optional[int] = None,
    verbose: bool = False,
) -> ComparisonResult:
    """Paper Fig. 2: 64x16 MIMO, Ns=6, N_rf=6, infinite-resolution phase shifters."""
    default_snr = tuple(float(x) for x in range(-10, 7, 2))
    snr_db = np.asarray(default_snr if snr_db_values is None else snr_db_values, dtype=np.float64)
    _validate_benchmark_args(num_trials, epsilon, snr_db)

    rng = np.random.default_rng(seed)
    channels = [generate_mimo_channel(64, 16, 15, rng=rng).H for _ in range(num_trials)]
    sigma_sq = 1.0
    evaluators: Dict[str, Evaluator] = {
        "Optimal Fully-Digital": lambda H, p, _r: fully_digital_mimo_spectral_efficiency(H, 6, p, sigma_sq),
        "Proposed Hybrid (b=inf, N_rf=6)": lambda H, p, _r: mimo_spectral_efficiency(
            H, 6, p, sigma_sq, n_rf_tx=6, n_rf_rx=6, epsilon=epsilon
        ),
    }
    return _run_paired_comparison(
        channels=channels,
        snr_db=snr_db,
        evaluators=evaluators,
        title="Fig. 2: 64x16 MIMO (Ns=6, N_rf=6, b=inf)",
        ylabel="Spectral Efficiency (bits/s/Hz)",
        seed=seed,
        verbose=verbose,
    )


def run_fig3(
    num_trials: int = 100,
    snr_db_values: Optional[Sequence[float]] = None,
    epsilon: float = 1e-4,
    seed: Optional[int] = None,
    verbose: bool = False,
) -> ComparisonResult:
    """Paper Fig. 3: 10x10 MIMO, Ns=2, N_rf=2, finite resolution b=1."""
    default_snr = tuple(float(x) for x in range(0, 31, 5))
    snr_db = np.asarray(default_snr if snr_db_values is None else snr_db_values, dtype=np.float64)
    _validate_benchmark_args(num_trials, epsilon, snr_db)

    rng = np.random.default_rng(seed)
    channels = [generate_mimo_channel(10, 10, 15, rng=rng).H for _ in range(num_trials)]
    sigma_sq = 1.0
    evaluators: Dict[str, Evaluator] = {
        "Exhaustive Search": lambda H, p, _r: exhaustive_mimo_spectral_efficiency(
            H, 2, p, sigma_sq, n_bits=1, n_rf_tx=2, n_rf_rx=2
        ),
        "Proposed Algorithm for b=1": lambda H, p, _r: mimo_spectral_efficiency(
            H, 2, p, sigma_sq, n_rf_tx=2, n_rf_rx=2, n_bits=1, epsilon=epsilon
        ),
        "Quantized-Proposed Algorithm for b=inf": lambda H, p, _r: quantized_mimo_spectral_efficiency(
            H, 2, p, sigma_sq, n_bits=1, n_rf_tx=2, n_rf_rx=2, epsilon=epsilon
        ),
    }
    return _run_paired_comparison(
        channels=channels,
        snr_db=snr_db,
        evaluators=evaluators,
        title="Fig. 3: 10x10 MIMO (Ns=2, N_rf=2, b=1)",
        ylabel="Spectral Efficiency (bits/s/Hz)",
        seed=seed,
        verbose=verbose,
    )


def run_fig4(
    num_trials: int = 100,
    snr_db_values: Optional[Sequence[float]] = None,
    epsilon: float = 1e-4,
    seed: Optional[int] = None,
    verbose: bool = False,
) -> ComparisonResult:
    """Paper Fig. 4: 64x16 MIMO, Ns=4, trading off RF chains against b=1 phase shifters."""
    default_snr = tuple(float(x) for x in range(-10, 7, 2))
    snr_db = np.asarray(default_snr if snr_db_values is None else snr_db_values, dtype=np.float64)
    _validate_benchmark_args(num_trials, epsilon, snr_db)

    rng = np.random.default_rng(seed)
    channels = [generate_mimo_channel(64, 16, 15, rng=rng).H for _ in range(num_trials)]
    sigma_sq = 1.0
    evaluators: Dict[str, Evaluator] = {
        "Optimal Fully-Digital": lambda H, p, _r: fully_digital_mimo_spectral_efficiency(H, 4, p, sigma_sq),
        "Proposed (b=inf, N_rf=4)": lambda H, p, _r: mimo_spectral_efficiency(
            H, 4, p, sigma_sq, n_rf_tx=4, n_rf_rx=4, epsilon=epsilon
        ),
        "Proposed (b=1, N_rf=7)": lambda H, p, _r: mimo_spectral_efficiency(
            H, 4, p, sigma_sq, n_rf_tx=7, n_rf_rx=7, n_bits=1, epsilon=epsilon
        ),
        "Proposed (b=1, N_rf=5)": lambda H, p, _r: mimo_spectral_efficiency(
            H, 4, p, sigma_sq, n_rf_tx=5, n_rf_rx=5, n_bits=1, epsilon=epsilon
        ),
        "Proposed (b=1, N_rf=4)": lambda H, p, _r: mimo_spectral_efficiency(
            H, 4, p, sigma_sq, n_rf_tx=4, n_rf_rx=4, n_bits=1, epsilon=epsilon
        ),
        "Quantized-Proposed (b=1, N_rf=4)": lambda H, p, _r: quantized_mimo_spectral_efficiency(
            H, 4, p, sigma_sq, n_bits=1, n_rf_tx=4, n_rf_rx=4, epsilon=epsilon
        ),
    }
    return _run_paired_comparison(
        channels=channels,
        snr_db=snr_db,
        evaluators=evaluators,
        title="Fig. 4: 64x16 MIMO (Ns=4, Finite Resolution b=1)",
        ylabel="Spectral Efficiency (bits/s/Hz)",
        seed=seed,
        verbose=verbose,
    )


def run_fig5(
    num_trials: int = 100,
    snr_db_values: Optional[Sequence[float]] = None,
    epsilon: float = 1e-4,
    seed: Optional[int] = None,
    verbose: bool = False,
) -> ComparisonResult:
    """Paper Fig. 5: 8-user MISO, N=64, infinite-resolution phase shifters."""
    default_snr = tuple(float(x) for x in range(-10, 11, 2))
    snr_db = np.asarray(default_snr if snr_db_values is None else snr_db_values, dtype=np.float64)
    _validate_benchmark_args(num_trials, epsilon, snr_db)

    rng = np.random.default_rng(seed)
    channels = [generate_mu_miso_channel(64, 8, 15, rng=rng).H for _ in range(num_trials)]
    sigma_sq = 1.0
    evaluators: Dict[str, Evaluator] = {
        "Fully-Digital ZF": lambda H, p, _r: fully_digital_zf_mu_miso_sum_rate(H, p, sigma_sq),
        "Proposed Algorithm 3 (N_rf=9, b=inf)": lambda H, p, r: mu_miso_sum_rate(
            H, 9, p, sigma_sq, epsilon=epsilon, rng=r
        ),
        "Phase-Matched [33] (N_rf=8, b=inf)": lambda H, p, _r: phase_matched_mu_miso_sum_rate(H, p, sigma_sq),
    }
    return _run_paired_comparison(
        channels=channels,
        snr_db=snr_db,
        evaluators=evaluators,
        title="Fig. 5: 8-User MISO (N=64, b=inf)",
        ylabel="Sum Rate (bits/s/Hz)",
        seed=seed,
        verbose=verbose,
    )


def run_fig6(
    num_trials: int = 100,
    snr_db_values: Optional[Sequence[float]] = None,
    epsilon: float = 1e-4,
    seed: Optional[int] = None,
    verbose: bool = False,
) -> ComparisonResult:
    """Paper Fig. 6: 4-user MISO, N=64, finite resolution b=1."""
    default_snr = tuple(float(x) for x in range(-10, 11, 2))
    snr_db = np.asarray(default_snr if snr_db_values is None else snr_db_values, dtype=np.float64)
    _validate_benchmark_args(num_trials, epsilon, snr_db)

    rng = np.random.default_rng(seed)
    channels = [generate_mu_miso_channel(64, 4, 15, rng=rng).H for _ in range(num_trials)]
    sigma_sq = 1.0
    evaluators: Dict[str, Evaluator] = {
        "Fully-Digital ZF": lambda H, p, _r: fully_digital_zf_mu_miso_sum_rate(H, p, sigma_sq),
        "Proposed Algorithm 3 (b=inf, N_rf=5)": lambda H, p, r: mu_miso_sum_rate(
            H, 5, p, sigma_sq, epsilon=epsilon, rng=r
        ),
        "Proposed Algorithm 3 (b=1, N_rf=5)": lambda H, p, r: mu_miso_sum_rate(
            H, 5, p, sigma_sq, n_bits=1, epsilon=epsilon, rng=r
        ),
        "Quantized-Proposed (b=1, N_rf=5)": lambda H, p, r: quantized_mu_miso_sum_rate(
            H, 5, p, sigma_sq, n_bits=1, epsilon=epsilon, rng=r
        ),
        "Quantized Phase-Matched [33] (b=1, N_rf=4)": lambda H, p, _r: phase_matched_mu_miso_sum_rate(
            H, p, sigma_sq, n_bits=1
        ),
    }
    return _run_paired_comparison(
        channels=channels,
        snr_db=snr_db,
        evaluators=evaluators,
        title="Fig. 6: 4-User MISO (N=64, Finite Resolution b=1)",
        ylabel="Sum Rate (bits/s/Hz)",
        seed=seed,
        verbose=verbose,
    )
