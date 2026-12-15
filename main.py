"""
Implementation of single-user point-to-point MIMO and downlink MU-MISO simulations
based on:
"Sohrabi, F., & Yu, W. (2016). Hybrid Digital and Analog Beamforming Design for Large-Scale Antenna Arrays"
Original code, Damian Filo, 2022

Comments often refer to specific figures and equations from the paper, as "(x)".
"""

import argparse
from typing import Optional, Sequence, Union

import matplotlib.pyplot as plt

from hbf import (
    ComparisonResult,
    MimoSimulationConfig,
    MuMisoSimulationConfig,
    SimulationResult,
    plot_comparison_curves,
    plot_spectral_efficiency,
    run_fig2,
    run_fig3,
    run_fig4,
    run_fig5,
    run_fig6,
    run_mimo_snr_sweep,
    run_mu_miso_snr_sweep,
)

_FIGURE_RUNNERS = {
    "fig2": run_fig2,
    "fig3": run_fig3,
    "fig4": run_fig4,
    "fig5": run_fig5,
    "fig6": run_fig6,
}


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse CLI arguments for hybrid beamforming simulations and paper presets."""
    parser = argparse.ArgumentParser(
        description="Simulate hybrid beamforming for point-to-point MIMO and MU-MISO.",
    )
    parser.add_argument(
        "--figure",
        choices=tuple(_FIGURE_RUNNERS.keys()),
        default=None,
        help="Run a multi-curve paper figure comparison preset (fig2..fig6)",
    )
    parser.add_argument(
        "--mode",
        choices=("mimo", "mu-miso"),
        default="mimo",
        help="Simulation mode when --figure is not set (default: mimo)",
    )
    parser.add_argument("--n-tx", type=int, default=64, help="Number of BS transmit antennas (default: 64)")
    parser.add_argument("--n-rx", type=int, default=16, help="Number of receive antennas in MIMO mode (default: 16)")
    parser.add_argument("--n-users", type=int, default=8, help="Number of users K in mu-miso mode (default: 8)")
    parser.add_argument("--n-streams", type=int, default=6, help="Number of data streams Ns (default: 6)")
    parser.add_argument(
        "--n-rf-tx",
        type=int,
        default=None,
        help="Transmit RF chains (default: n-streams for MIMO, n-users+1 for MU-MISO)",
    )
    parser.add_argument("--n-rf-rx", type=int, default=None, help="Receive RF chains in MIMO mode (default: n-streams)")
    parser.add_argument("--n-bits", type=int, default=None, help="Phase shifter resolution in bits (default: infinite)")
    parser.add_argument("--n-paths", type=int, default=15, help="Number of channel scatterers L (default: 15)")
    parser.add_argument("--sigma-sq", type=float, default=40.0, help="Noise variance sigma^2 (default: 40.0)")
    parser.add_argument("--epsilon", type=float, default=1e-4, help="Algorithm convergence threshold (default: 1e-4)")
    parser.add_argument("--trials", type=int, default=20, help="Channel realizations per SNR step (default: 20)")
    parser.add_argument("--snr-min", type=int, default=-10, help="Minimum SNR in dB, inclusive (default: -10)")
    parser.add_argument("--snr-max", type=int, default=9, help="Maximum SNR in dB, inclusive (default: 9)")
    parser.add_argument("--snr-step", type=int, default=1, help="SNR step size in dB (default: 1)")
    parser.add_argument("--seed", type=int, default=None, help="Optional RNG seed for reproducibility")
    parser.add_argument("--save", type=str, default=None, help="Optional file path to save the plot")
    parser.add_argument("--no-show", action="store_true", help="Do not display the interactive plot window")
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> Union[SimulationResult, ComparisonResult]:
    """Run the configured hybrid beamforming simulation and plot results."""
    args = parse_args(argv)
    show = not args.no_show

    if args.figure is not None:
        runner = _FIGURE_RUNNERS[args.figure]
        result = runner(
            num_trials=args.trials,
            epsilon=args.epsilon,
            seed=args.seed,
            verbose=True,
        )
        fig, _ = plot_comparison_curves(result, save_path=args.save, show=show)
        if not show:
            plt.close(fig)
        return result

    if args.snr_step < 1:
        raise ValueError(f"--snr-step must be >= 1, got {args.snr_step}")
    if args.snr_min > args.snr_max:
        raise ValueError(f"--snr-min ({args.snr_min}) must be <= --snr-max ({args.snr_max})")

    snr_db_values = tuple(float(x) for x in range(args.snr_min, args.snr_max + 1, args.snr_step))

    if args.mode == "mu-miso":
        n_rf = (args.n_users + 1) if args.n_rf_tx is None else args.n_rf_tx
        config = MuMisoSimulationConfig(
            n_tx=args.n_tx,
            n_users=args.n_users,
            n_rf=n_rf,
            n_bits=args.n_bits,
            n_paths=args.n_paths,
            sigma_sq=args.sigma_sq,
            epsilon=args.epsilon,
            num_trials=args.trials,
            snr_db_values=snr_db_values,
            seed=args.seed,
        )
        result_mu = run_mu_miso_snr_sweep(config, verbose=True)
        fig, _ = plot_spectral_efficiency(result_mu, save_path=args.save, show=show)
        if not show:
            plt.close(fig)
        return result_mu

    config_mimo = MimoSimulationConfig(
        n_tx=args.n_tx,
        n_rx=args.n_rx,
        n_streams=args.n_streams,
        n_rf_tx=args.n_rf_tx,
        n_rf_rx=args.n_rf_rx,
        n_bits=args.n_bits,
        n_paths=args.n_paths,
        sigma_sq=args.sigma_sq,
        epsilon=args.epsilon,
        num_trials=args.trials,
        snr_db_values=snr_db_values,
        seed=args.seed,
    )
    result_mimo = run_mimo_snr_sweep(config_mimo, verbose=True)
    fig, _ = plot_spectral_efficiency(result_mimo, save_path=args.save, show=show)
    if not show:
        plt.close(fig)
    return result_mimo


if __name__ == "__main__":
    main()
