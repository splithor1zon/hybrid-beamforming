# Hybrid Beamforming Demo

> **Original 2022 implementation:** The original single-file, non-AI implementation (updated only with minimal bug and dependency compatibility fixes) is preserved in [`original-impl/`](original-impl/). The root directory contains the refactored, modular full-paper implementation (`hbf/`, `main.py`, and `tests/`).

Python implementation of the paper (assisted with Gemini 4 Neon):
**"Sohrabi, Foad, & Yu, Wei (2016). Hybrid Digital and Analog Beamforming Design for Large-Scale Antenna Arrays."**

## Motivation

Moving to millimeter-wave (mmWave) frequencies introduces severe path loss and penetration loss, which can be compensated by deploying large-scale antenna arrays for highly directional beamforming and spatial multiplexing. Conventional fully digital beamforming requires one dedicated RF chain per antenna element, which becomes prohibitive in cost and power consumption for large arrays.

This paper studies a two-stage **hybrid digital and analog beamforming** architecture combining a low-dimensional baseband digital beamformer with an analog RF phase-shifter network. The authors show that:
- Any fully digital beamformer can be realized **exactly** with $N^{\text{RF}} \ge 2 N_s$ RF chains (independent of antenna count).
- Near-optimal spectral efficiency can still be achieved when $N_s \le N^{\text{RF}} < 2 N_s$ via heuristic coordinate-ascent designs for both point-to-point MIMO and downlink MU-MISO.
- Accounting directly for finite-resolution phase shifters (e.g., $b = 1$ bit) during optimization substantially outperforms naive post-quantization, and adding a few extra RF chains trades off phase-shifter resolution.

## System Model

![System Model](https://github.com/splithor1zon/hybrid-beamforming/assets/43297553/e88b16e8-361d-45ea-8c68-e6f8a4341321)

*Figure 1: Block diagram of a MIMO system with hybrid digital and analog beamforming.*

The transmitter splits precoding into a digital baseband stage ($\mathbf{V_{\mathrm{D}}}$) across $N_t^{\text{RF}}$ RF chains and an analog phase-shifter network ($\mathbf{V_{\mathrm{RF}}}$, constant-modulus entries). At the receiver (for multi-antenna users), signals pass through an analog combiner ($\mathbf{W_{\mathrm{RF}}}$), $N_r^{\text{RF}}$ RF chains, and a digital combiner ($\mathbf{W_{\mathrm{D}}}$).

The library covers both scenarios analyzed in the paper:
1. **Single-User Point-to-Point MIMO** ($\min(N, M) \gg N_s$): Jointly maximizing spectral efficiency under a total transmit power budget using Algorithm 1, Algorithm 2 (with KKT water-filling), $N_s < N^{\text{RF}} < 2 N_s$ extensions, finite-resolution phase shifters, and exact $N^{\text{RF}} \ge 2 N_s$ realization.
2. **Downlink Multi-User Massive MISO (MU-MISO)** ($N \gg K$, single-antenna users $M = 1$): Maximizing weighted sum rate with zero-forcing digital precoding, weighted water-filling, and Algorithm 3 (infinite and 1D finite-resolution search).

## Project Structure

- [`original-impl/`](original-impl/) — Original 2022 single-file implementation ([`original-impl/main.py`](original-impl/main.py)) with minimal bug/compatibility fixes and its [`requirements.txt`](original-impl/requirements.txt).
- [`hbf/`](hbf/) — Modular hybrid beamforming library:
  - [`hbf/channel.py`](hbf/channel.py) — ULA array responses and geometric MIMO / MU-MISO channel models (Eqs. 33–34).
  - [`hbf/water_filling.py`](hbf/water_filling.py) — Closed-form KKT water-filling (Eq. 11) and weighted water-filling (Eq. 23).
  - [`hbf/exact_realization.py`](hbf/exact_realization.py) — Exact hybrid realization for $N^{\text{RF}} \ge 2N_s$ (Proposition 2) and rank-deficient $N^{\text{RF}} \ge 2r$ (Remark 2).
  - [`hbf/quantization.py`](hbf/quantization.py) — Finite-resolution phase-shifter codebooks and quantization $\mathcal{Q}(\psi(\cdot))$ (Eq. 31).
  - [`hbf/mimo.py`](hbf/mimo.py) — Point-to-point MIMO Algorithms 1 & 2, $N_s < N^{\text{RF}} < 2N_s$, finite-resolution coordinate ascent, exhaustive search, post-quantization baseline, and optimal SVD fully digital baseline.
  - [`hbf/mu_miso.py`](hbf/mu_miso.py) — Downlink MU-MISO Algorithm 3 (Eqs. 20–29, finite-resolution Eq. 32), fully digital ZF, phase-matched [33], and post-quantization baselines.
  - [`hbf/simulation.py`](hbf/simulation.py) — Monte Carlo SNR sweep runners for MIMO and MU-MISO.
  - [`hbf/benchmarks.py`](hbf/benchmarks.py) — Paired-channel benchmark presets reproducing Paper Figs. 2–6.
  - [`hbf/plotting.py`](hbf/plotting.py) — Single-curve and multi-curve SNR plotting utilities.
- [`main.py`](main.py) — CLI entrypoint for custom simulations and Paper Figs. 2–6 presets.
- [`tests/`](tests/) — `unittest` suite covering channels, water-filling, exact realization, quantization, MIMO, MU-MISO, benchmarks, simulation sweeps, plotting, and CLI dispatch.

## Setup & Usage

Install dependencies into a Python environment using [`requirements.txt`](requirements.txt):

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

### Reproducing Paper Figures (Figs. 2–6)

```powershell
.\.venv\Scripts\python.exe main.py --figure fig2 --trials 100 --seed 42 --save fig2.png --no-show
.\.venv\Scripts\python.exe main.py --figure fig3 --trials 100 --seed 42 --save fig3.png --no-show
.\.venv\Scripts\python.exe main.py --figure fig4 --trials 100 --seed 42 --save fig4.png --no-show
.\.venv\Scripts\python.exe main.py --figure fig5 --trials 100 --seed 42 --save fig5.png --no-show
.\.venv\Scripts\python.exe main.py --figure fig6 --trials 100 --seed 42 --save fig6.png --no-show
```

*(Omit `--no-show` to view plots interactively, or reduce `--trials` for faster previews.)*

### Custom Sweeps & Original Implementation

```powershell
# Custom point-to-point MIMO sweep (64x16, Ns=4, Nrf=6, 1-bit phase shifters)
.\.venv\Scripts\python.exe main.py --mode mimo --n-tx 64 --n-rx 16 --n-streams 4 --n-rf-tx 6 --n-rf-rx 6 --n-bits 1 --trials 20 --snr-min -10 --snr-max 6 --snr-step 2 --seed 42

# Custom MU-MISO sweep (N=64, K=4 users, Nrf=5, 1-bit phase shifters)
.\.venv\Scripts\python.exe main.py --mode mu-miso --n-tx 64 --n-users 4 --n-rf-tx 5 --n-bits 1 --trials 20 --snr-min -10 --snr-max 10 --snr-step 2 --seed 42

# Original 2022 single-file implementation
.\.venv\Scripts\python.exe original-impl\main.py
```

### Running Tests

```powershell
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
```

## Simulation Results

### Figure 2 — Point-to-Point MIMO ($64 \times 16$, $N^{\text{RF}} = N_s = 6$, $b = \infty$)
![Fig. 2](fig2.png)

### Figure 3 — Small MIMO Finite Resolution ($10 \times 10$, $N^{\text{RF}} = N_s = 2$, $b = 1$)
![Fig. 3](fig3.png)

### Figure 4 — Trading Off RF Chains vs. 1-Bit Phase Shifters ($64 \times 16$, $N_s = 4$, $b = 1$)
![Fig. 4](fig4.png)

### Figure 5 — Downlink 8-User MISO ($N = 64$, $K = 8$, $b = \infty$)
![Fig. 5](fig5.png)

### Figure 6 — Downlink 4-User MISO with 1-Bit Phase Shifters ($N = 64$, $K = 4$, $b = 1$)
![Fig. 6](fig6.png)

## Reference

F. Sohrabi and W. Yu, *"Hybrid Digital and Analog Beamforming Design for Large-Scale Antenna Arrays,"* IEEE Journal of Selected Topics in Signal Processing, vol. 10, no. 3, pp. 501–513, Apr. 2016. (Authors' MATLAB reference repository: https://github.com/cao-mengyuan/HBF-simulation-code)

---

*Feedback and contributions are welcome.*
