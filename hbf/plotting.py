"""Plotting utilities for hybrid beamforming simulation results."""

from typing import Optional, Tuple

import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.figure import Figure
import numpy as np

from .simulation import ComparisonResult, SimulationResult


def plot_spectral_efficiency(
    result: SimulationResult,
    title: Optional[str] = None,
    save_path: Optional[str] = None,
    show: bool = True,
) -> Tuple[Figure, Axes]:
    """
    Plot spectral efficiency (bits/s/Hz) versus SNR (dB).

    Parameters
    ----------
    result : SimulationResult
        Simulation sweep output.
    title : str, optional
        Optional figure title.
    save_path : str, optional
        Optional output path to save the figure.
    show : bool
        Display the figure with plt.show() when True.

    Returns
    -------
    (Figure, Axes)
        Created Matplotlib figure and axes.
    """
    fig, ax = plt.subplots()
    ax.plot(result.snr_db, result.spectral_efficiency, marker=".")
    ax.set_xlabel("SNR (dB)")
    ax.set_ylabel("Spectral Efficiency (bits/s/Hz)")
    if result.snr_db.size > 1:
        ax.set_xlim([float(np.min(result.snr_db)), float(np.max(result.snr_db))])

    max_val = float(np.max(result.spectral_efficiency)) if result.spectral_efficiency.size > 0 else 0.0
    y_top = max(5, int(np.ceil(max_val / 5.0) * 5))
    ax.set_ylim([0, y_top])
    ax.grid(True)

    if title is not None:
        ax.set_title(title)

    if save_path is not None:
        fig.savefig(save_path, dpi=150, bbox_inches="tight")

    if show:
        plt.show()

    return fig, ax


def plot_comparison_curves(
    result: ComparisonResult,
    save_path: Optional[str] = None,
    show: bool = True,
) -> Tuple[Figure, Axes]:
    """
    Plot multi-curve SNR comparison results (e.g., Paper Figs. 2-6).
    """
    if not result.curves:
        raise ValueError("ComparisonResult.curves must contain at least one curve")

    markers = ("o", "s", "^", "d", "v", "x", "*")
    fig, ax = plt.subplots()
    max_val = 0.0
    for idx, (name, values) in enumerate(result.curves.items()):
        ax.plot(result.snr_db, values, marker=markers[idx % len(markers)], label=name)
        if values.size > 0:
            max_val = max(max_val, float(np.max(values)))

    ax.set_xlabel("SNR (dB)")
    ax.set_ylabel(result.ylabel)
    ax.set_title(result.title)
    if result.snr_db.size > 1:
        ax.set_xlim([float(np.min(result.snr_db)), float(np.max(result.snr_db))])

    y_top = max(5, int(np.ceil(max_val / 5.0) * 5))
    ax.set_ylim([0, y_top])
    ax.grid(True)
    ax.legend()

    if save_path is not None:
        fig.savefig(save_path, dpi=150, bbox_inches="tight")

    if show:
        plt.show()

    return fig, ax
