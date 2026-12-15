import io
import unittest
from contextlib import redirect_stdout
from typing import Optional

import matplotlib

matplotlib.use("Agg")
import numpy as np

from hbf.benchmarks import run_fig2, run_fig3, run_fig4, run_fig5, run_fig6
from hbf.simulation import ComparisonResult, SimulationResult
import main as cli_main


class TestBenchmarksAndCli(unittest.TestCase):
    def _assert_comparison_valid(
        self,
        res: ComparisonResult,
        expected_keys: tuple,
        fd_key: Optional[str],
        n_snr: int,
    ) -> None:
        self.assertIsInstance(res, ComparisonResult)
        self.assertEqual(tuple(res.curves.keys()), expected_keys)
        fd_vals = res.curves[fd_key] if fd_key is not None else None
        for key, vals in res.curves.items():
            self.assertEqual(vals.shape, (n_snr,), msg=f"Shape mismatch for {key}")
            self.assertTrue(np.all(np.isfinite(vals)), msg=f"Non-finite values for {key}")
            self.assertTrue(np.all(vals >= 0.0), msg=f"Negative values for {key}")
            if fd_vals is not None:
                self.assertTrue(np.all(vals <= fd_vals + 1e-9), msg=f"{key} exceeded FD baseline")

    def test_paper_figure_runners_smoke(self) -> None:
        r2 = run_fig2(num_trials=2, snr_db_values=(-10.0, 6.0), epsilon=1e-3, seed=42)
        self._assert_comparison_valid(
            r2,
            ("Optimal Fully-Digital", "Proposed Hybrid (b=inf, N_rf=6)"),
            "Optimal Fully-Digital",
            2,
        )

        r3 = run_fig3(num_trials=2, snr_db_values=(0.0, 20.0), epsilon=1e-3, seed=42)
        self._assert_comparison_valid(
            r3,
            (
                "Exhaustive Search",
                "Proposed Algorithm for b=1",
                "Quantized-Proposed Algorithm for b=inf",
            ),
            None,
            2,
        )

        r4 = run_fig4(num_trials=2, snr_db_values=(-10.0, 6.0), epsilon=1e-3, seed=42)
        self._assert_comparison_valid(
            r4,
            (
                "Optimal Fully-Digital",
                "Proposed (b=inf, N_rf=4)",
                "Proposed (b=1, N_rf=7)",
                "Proposed (b=1, N_rf=5)",
                "Proposed (b=1, N_rf=4)",
                "Quantized-Proposed (b=1, N_rf=4)",
            ),
            "Optimal Fully-Digital",
            2,
        )

        r5 = run_fig5(num_trials=2, snr_db_values=(-10.0, 10.0), epsilon=1e-3, seed=42)
        self._assert_comparison_valid(
            r5,
            (
                "Fully-Digital ZF",
                "Proposed Algorithm 3 (N_rf=9, b=inf)",
                "Phase-Matched [33] (N_rf=8, b=inf)",
            ),
            "Fully-Digital ZF",
            2,
        )

        r6 = run_fig6(num_trials=2, snr_db_values=(-10.0, 10.0), epsilon=1e-3, seed=42)
        self._assert_comparison_valid(
            r6,
            (
                "Fully-Digital ZF",
                "Proposed Algorithm 3 (b=inf, N_rf=5)",
                "Proposed Algorithm 3 (b=1, N_rf=5)",
                "Quantized-Proposed (b=1, N_rf=5)",
                "Quantized Phase-Matched [33] (b=1, N_rf=4)",
            ),
            "Fully-Digital ZF",
            2,
        )

    def test_cli_main_dispatch(self) -> None:
        buf = io.StringIO()
        with redirect_stdout(buf):
            res_mimo = cli_main.main(
                [
                    "--mode",
                    "mimo",
                    "--n-tx",
                    "16",
                    "--n-rx",
                    "8",
                    "--n-streams",
                    "2",
                    "--trials",
                    "2",
                    "--snr-min",
                    "-10",
                    "--snr-max",
                    "0",
                    "--snr-step",
                    "10",
                    "--seed",
                    "42",
                    "--no-show",
                ]
            )
            res_mu = cli_main.main(
                [
                    "--mode",
                    "mu-miso",
                    "--n-tx",
                    "16",
                    "--n-users",
                    "3",
                    "--trials",
                    "2",
                    "--snr-min",
                    "-10",
                    "--snr-max",
                    "0",
                    "--snr-step",
                    "10",
                    "--seed",
                    "42",
                    "--no-show",
                ]
            )
            res_fig = cli_main.main(
                [
                    "--figure",
                    "fig3",
                    "--trials",
                    "2",
                    "--epsilon",
                    "1e-3",
                    "--seed",
                    "42",
                    "--no-show",
                ]
            )
        self.assertIsInstance(res_mimo, SimulationResult)
        self.assertIsInstance(res_mu, SimulationResult)
        self.assertIsInstance(res_fig, ComparisonResult)


if __name__ == "__main__":
    unittest.main()
