"""Simulation sweep runners for hybrid beamforming."""

from dataclasses import dataclass
from typing import Dict, Optional, Tuple

import numpy as np

from .channel import generate_mimo_channel, generate_mu_miso_channel
from .mimo import mimo_spectral_efficiency
from .mu_miso import mu_miso_sum_rate
from .quantization import phase_codebook


@dataclass(frozen=True)
class MimoSimulationConfig:
    """Configuration for a point-to-point MIMO SNR sweep simulation."""

    n_tx: int = 64
    n_rx: int = 16
    n_streams: int = 6
    n_rf_tx: Optional[int] = None
    n_rf_rx: Optional[int] = None
    n_bits: Optional[int] = None
    n_paths: int = 15
    antenna_spacing: float = 0.5
    sigma_sq: float = 40.0
    epsilon: float = 1e-4
    max_iters: int = 1000
    num_trials: int = 20
    snr_db_values: Tuple[float, ...] = tuple(float(x) for x in range(-10, 10))
    seed: Optional[int] = None


@dataclass(frozen=True)
class SimulationResult:
    """Aggregated spectral efficiency results across SNR points."""

    snr_db: np.ndarray
    spectral_efficiency: np.ndarray


def _validate_config(config: MimoSimulationConfig) -> None:
    if config.n_tx < 1:
        raise ValueError(f"n_tx must be >= 1, got {config.n_tx}")
    if config.n_rx < 1:
        raise ValueError(f"n_rx must be >= 1, got {config.n_rx}")
    max_streams = min(config.n_tx, config.n_rx)
    if not (1 <= config.n_streams <= max_streams):
        raise ValueError(
            f"n_streams must satisfy 1 <= n_streams <= {max_streams}, got {config.n_streams}"
        )
    n_rf_t = config.n_streams if config.n_rf_tx is None else config.n_rf_tx
    n_rf_r = config.n_streams if config.n_rf_rx is None else config.n_rf_rx
    if not (config.n_streams <= n_rf_t <= config.n_tx):
        raise ValueError(
            f"n_rf_tx must satisfy {config.n_streams} <= n_rf_tx <= {config.n_tx}, got {n_rf_t}"
        )
    if not (config.n_streams <= n_rf_r <= config.n_rx):
        raise ValueError(
            f"n_rf_rx must satisfy {config.n_streams} <= n_rf_rx <= {config.n_rx}, got {n_rf_r}"
        )
    if config.n_bits is not None:
        phase_codebook(config.n_bits)
    if config.n_paths < 1:
        raise ValueError(f"n_paths must be >= 1, got {config.n_paths}")
    if config.sigma_sq <= 0.0:
        raise ValueError(f"sigma_sq must be > 0, got {config.sigma_sq}")
    if config.epsilon <= 0.0:
        raise ValueError(f"epsilon must be > 0, got {config.epsilon}")
    if config.max_iters < 1:
        raise ValueError(f"max_iters must be >= 1, got {config.max_iters}")
    if config.num_trials < 1:
        raise ValueError(f"num_trials must be >= 1, got {config.num_trials}")
    if len(config.snr_db_values) < 1:
        raise ValueError("snr_db_values must contain at least one SNR value")


def run_mimo_snr_sweep(
    config: MimoSimulationConfig,
    verbose: bool = False,
) -> SimulationResult:
    """
    Run Monte Carlo spectral efficiency sweep over SNR for point-to-point MIMO.

    Parameters
    ----------
    config : MimoSimulationConfig
        Simulation parameters.
    verbose : bool
        Print average spectral efficiency for each SNR step when True.

    Returns
    -------
    SimulationResult
        SNR grid (dB) and averaged spectral efficiency (bits/s/Hz).
    """
    _validate_config(config)

    rng = np.random.default_rng(config.seed)
    snr_db = np.asarray(config.snr_db_values, dtype=np.float64)
    spectral_efficiency = np.zeros(snr_db.shape, dtype=np.float64)

    for idx, snr in enumerate(snr_db):
        total_power = (10.0 ** (snr / 10.0)) * config.sigma_sq
        acc = 0.0
        for _ in range(config.num_trials):
            channel = generate_mimo_channel(
                n_tx=config.n_tx,
                n_rx=config.n_rx,
                n_paths=config.n_paths,
                antenna_spacing=config.antenna_spacing,
                rng=rng,
            )
            acc += mimo_spectral_efficiency(
                H=channel.H,
                n_streams=config.n_streams,
                total_power=total_power,
                sigma_sq=config.sigma_sq,
                n_rf_tx=config.n_rf_tx,
                n_rf_rx=config.n_rf_rx,
                n_bits=config.n_bits,
                epsilon=config.epsilon,
                max_iters=config.max_iters,
            )
        spectral_efficiency[idx] = acc / config.num_trials
        if verbose:
            print(f"{snr:g}dB: {spectral_efficiency[idx]}")

    return SimulationResult(snr_db=snr_db, spectral_efficiency=spectral_efficiency)


@dataclass(frozen=True)
class ComparisonResult:
    """Multi-curve spectral efficiency or sum-rate comparison across SNR."""

    snr_db: np.ndarray
    curves: Dict[str, np.ndarray]
    title: str
    ylabel: str = "Spectral Efficiency (bits/s/Hz)"


@dataclass(frozen=True)
class MuMisoSimulationConfig:
    """Configuration for a downlink MU-MISO SNR sweep simulation."""

    n_tx: int = 64
    n_users: int = 8
    n_rf: int = 9
    n_paths: int = 15
    antenna_spacing: float = 0.5
    sigma_sq: float = 1.0
    weights: Optional[Tuple[float, ...]] = None
    n_bits: Optional[int] = None
    epsilon: float = 1e-4
    max_inner_iters: int = 100
    max_outer_iters: int = 20
    num_trials: int = 20
    snr_db_values: Tuple[float, ...] = tuple(float(x) for x in range(-10, 11, 2))
    seed: Optional[int] = None


def _validate_mu_miso_config(config: MuMisoSimulationConfig) -> None:
    if config.n_tx < 2:
        raise ValueError(f"n_tx must be >= 2, got {config.n_tx}")
    if not (1 <= config.n_users < config.n_tx):
        raise ValueError(
            f"n_users must satisfy 1 <= n_users < {config.n_tx}, got {config.n_users}"
        )
    if not (config.n_users < config.n_rf <= config.n_tx):
        raise ValueError(
            f"n_rf must satisfy {config.n_users} < n_rf <= {config.n_tx}, got {config.n_rf}"
        )
    if config.n_bits is not None:
        phase_codebook(config.n_bits)
    if config.weights is not None:
        beta = np.asarray(config.weights, dtype=np.float64)
        if beta.ndim != 1 or beta.shape[0] != config.n_users:
            raise ValueError(
                f"weights must have length {config.n_users}, got shape {beta.shape}"
            )
        if np.any(beta < 0.0) or not np.any(beta > 0.0):
            raise ValueError("weights must be non-negative with at least one positive entry")
    if config.n_paths < 1:
        raise ValueError(f"n_paths must be >= 1, got {config.n_paths}")
    if config.sigma_sq <= 0.0:
        raise ValueError(f"sigma_sq must be > 0, got {config.sigma_sq}")
    if config.epsilon <= 0.0:
        raise ValueError(f"epsilon must be > 0, got {config.epsilon}")
    if config.max_inner_iters < 1:
        raise ValueError(f"max_inner_iters must be >= 1, got {config.max_inner_iters}")
    if config.max_outer_iters < 1:
        raise ValueError(f"max_outer_iters must be >= 1, got {config.max_outer_iters}")
    if config.num_trials < 1:
        raise ValueError(f"num_trials must be >= 1, got {config.num_trials}")
    if len(config.snr_db_values) < 1:
        raise ValueError("snr_db_values must contain at least one SNR value")


def run_mu_miso_snr_sweep(
    config: MuMisoSimulationConfig,
    verbose: bool = False,
) -> SimulationResult:
    """
    Run Monte Carlo weighted sum-rate sweep over SNR for downlink MU-MISO.
    """
    _validate_mu_miso_config(config)

    rng = np.random.default_rng(config.seed)
    snr_db = np.asarray(config.snr_db_values, dtype=np.float64)
    sum_rates = np.zeros(snr_db.shape, dtype=np.float64)
    beta = None if config.weights is None else np.asarray(config.weights, dtype=np.float64)

    for idx, snr in enumerate(snr_db):
        total_power = (10.0 ** (snr / 10.0)) * config.sigma_sq
        acc = 0.0
        for _ in range(config.num_trials):
            channel = generate_mu_miso_channel(
                n_tx=config.n_tx,
                n_users=config.n_users,
                n_paths=config.n_paths,
                antenna_spacing=config.antenna_spacing,
                rng=rng,
            )
            acc += mu_miso_sum_rate(
                H=channel.H,
                n_rf=config.n_rf,
                total_power=total_power,
                sigma_sq=config.sigma_sq,
                weights=beta,
                n_bits=config.n_bits,
                epsilon=config.epsilon,
                max_inner_iters=config.max_inner_iters,
                max_outer_iters=config.max_outer_iters,
                rng=rng,
            )
        sum_rates[idx] = acc / config.num_trials
        if verbose:
            print(f"{snr:g}dB: {sum_rates[idx]}")

    return SimulationResult(snr_db=snr_db, spectral_efficiency=sum_rates)
