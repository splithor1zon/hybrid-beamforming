import os
import tempfile
import unittest

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from hbf.plotting import plot_comparison_curves, plot_spectral_efficiency
from hbf.simulation import (
    ComparisonResult,
    MimoSimulationConfig,
    MuMisoSimulationConfig,
    SimulationResult,
    run_mimo_snr_sweep,
    run_mu_miso_snr_sweep,
)


class TestSimulationAndPlotting(unittest.TestCase):
    def test_run_mimo_snr_sweep_reproducible_and_monotonic(self) -> None:
        cfg1 = MimoSimulationConfig(
            n_tx=16,
            n_rx=8,
            n_streams=2,
            n_paths=6,
            num_trials=4,
            snr_db_values=(-10.0, 0.0, 10.0),
            seed=99,
        )
        cfg2 = MimoSimulationConfig(
            n_tx=16,
            n_rx=8,
            n_streams=2,
            n_paths=6,
            num_trials=4,
            snr_db_values=(-10.0, 0.0, 10.0),
            seed=99,
        )
        res1 = run_mimo_snr_sweep(cfg1, verbose=False)
        res2 = run_mimo_snr_sweep(cfg2, verbose=False)

        self.assertIsInstance(res1, SimulationResult)
        self.assertEqual(res1.snr_db.shape, (3,))
        self.assertEqual(res1.spectral_efficiency.shape, (3,))
        self.assertTrue(np.array_equal(res1.spectral_efficiency, res2.spectral_efficiency))
        self.assertLess(res1.spectral_efficiency[0], res1.spectral_efficiency[1])
        self.assertLess(res1.spectral_efficiency[1], res1.spectral_efficiency[2])

    def test_run_mimo_snr_sweep_with_extra_rf_chains(self) -> None:
        cfg = MimoSimulationConfig(
            n_tx=16,
            n_rx=8,
            n_streams=2,
            n_rf_tx=3,
            n_rf_rx=3,
            n_paths=6,
            num_trials=3,
            snr_db_values=(-10.0, 5.0),
            seed=7,
        )
        res = run_mimo_snr_sweep(cfg, verbose=False)
        self.assertEqual(res.spectral_efficiency.shape, (2,))
        self.assertLess(res.spectral_efficiency[0], res.spectral_efficiency[1])

    def test_run_mimo_snr_sweep_with_finite_resolution(self) -> None:
        cfg = MimoSimulationConfig(
            n_tx=16,
            n_rx=8,
            n_streams=2,
            n_rf_tx=3,
            n_rf_rx=3,
            n_bits=1,
            n_paths=6,
            num_trials=3,
            snr_db_values=(-10.0, 5.0),
            seed=7,
        )
        res = run_mimo_snr_sweep(cfg, verbose=False)
        self.assertEqual(res.spectral_efficiency.shape, (2,))
        self.assertLess(res.spectral_efficiency[0], res.spectral_efficiency[1])

    def test_invalid_config_raises(self) -> None:
        with self.assertRaises(ValueError):
            run_mimo_snr_sweep(MimoSimulationConfig(n_tx=4, n_rx=4, n_streams=5))
        with self.assertRaises(ValueError):
            run_mimo_snr_sweep(MimoSimulationConfig(n_tx=8, n_rx=8, n_streams=4, n_rf_tx=3))
        with self.assertRaises(ValueError):
            run_mimo_snr_sweep(MimoSimulationConfig(n_tx=8, n_rx=8, n_streams=4, n_rf_rx=9))
        with self.assertRaises(ValueError):
            run_mimo_snr_sweep(MimoSimulationConfig(n_tx=8, n_rx=8, n_streams=4, n_bits=0))
        with self.assertRaises(ValueError):
            run_mimo_snr_sweep(MimoSimulationConfig(snr_db_values=()))
        with self.assertRaises(ValueError):
            run_mimo_snr_sweep(MimoSimulationConfig(num_trials=0))

    def test_plot_spectral_efficiency_saves_png(self) -> None:
        result = SimulationResult(
            snr_db=np.array([-10.0, 0.0, 10.0]),
            spectral_efficiency=np.array([5.0, 12.0, 22.0]),
        )
        with tempfile.TemporaryDirectory() as tmp_dir:
            out_path = os.path.join(tmp_dir, "se_plot.png")
            fig, ax = plot_spectral_efficiency(
                result,
                title="Test MIMO Sweep",
                save_path=out_path,
                show=False,
            )
            try:
                self.assertTrue(os.path.isfile(out_path))
                self.assertGreater(os.path.getsize(out_path), 0)
                self.assertEqual(ax.get_title(), "Test MIMO Sweep")
            finally:
                plt.close(fig)

    def test_run_mu_miso_snr_sweep_and_validation(self) -> None:
        cfg1 = MuMisoSimulationConfig(
            n_tx=16,
            n_users=3,
            n_rf=4,
            n_paths=6,
            num_trials=3,
            snr_db_values=(-10.0, 0.0, 10.0),
            seed=19,
        )
        cfg2 = MuMisoSimulationConfig(
            n_tx=16,
            n_users=3,
            n_rf=4,
            n_paths=6,
            num_trials=3,
            snr_db_values=(-10.0, 0.0, 10.0),
            seed=19,
        )
        res1 = run_mu_miso_snr_sweep(cfg1, verbose=False)
        res2 = run_mu_miso_snr_sweep(cfg2, verbose=False)
        self.assertEqual(res1.snr_db.shape, (3,))
        self.assertEqual(res1.spectral_efficiency.shape, (3,))
        self.assertTrue(np.array_equal(res1.spectral_efficiency, res2.spectral_efficiency))
        self.assertLess(res1.spectral_efficiency[0], res1.spectral_efficiency[1])
        self.assertLess(res1.spectral_efficiency[1], res1.spectral_efficiency[2])

        with self.assertRaises(ValueError):
            run_mu_miso_snr_sweep(MuMisoSimulationConfig(n_tx=8, n_users=4, n_rf=4))
        with self.assertRaises(ValueError):
            run_mu_miso_snr_sweep(MuMisoSimulationConfig(n_tx=8, n_users=4, n_rf=5, n_bits=0))
        with self.assertRaises(ValueError):
            run_mu_miso_snr_sweep(MuMisoSimulationConfig(n_tx=8, n_users=4, n_rf=5, weights=(1.0, 1.0)))

    def test_plot_comparison_curves_saves_png(self) -> None:
        comp = ComparisonResult(
            snr_db=np.array([-10.0, 0.0, 10.0]),
            curves={
                "Baseline": np.array([5.0, 15.0, 25.0]),
                "Proposed": np.array([4.5, 14.0, 24.0]),
            },
            title="Test Comparison",
            ylabel="Sum Rate (bits/s/Hz)",
        )
        with tempfile.TemporaryDirectory() as tmp_dir:
            out_path = os.path.join(tmp_dir, "comp.png")
            fig, ax = plot_comparison_curves(comp, save_path=out_path, show=False)
            try:
                self.assertTrue(os.path.isfile(out_path))
                self.assertGreater(os.path.getsize(out_path), 0)
                self.assertEqual(ax.get_title(), "Test Comparison")
                legend = ax.get_legend()
                self.assertIsNotNone(legend)
                labels = [t.get_text() for t in legend.get_texts()]
                self.assertEqual(labels, ["Baseline", "Proposed"])
            finally:
                plt.close(fig)


if __name__ == "__main__":
    unittest.main()
