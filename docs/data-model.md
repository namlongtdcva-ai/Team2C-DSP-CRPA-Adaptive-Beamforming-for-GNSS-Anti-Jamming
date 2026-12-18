# Data model

Common baseline: Baseline v1.0 (draft 1.0, 13/12/2026). Each scenario contains exactly one jammer
and complex Gaussian noise. GNSS satellite signals are not simulated.

## System parameters

| Parameter | Value |
|---|---|
| Array | Uniform circular array (UCA), M = 4 antennas, XY plane |
| RF reference frequency f_RF | 1575.42 MHz |
| Wavelength λ | c / f_RF ≈ 0.19029 m |
| Adjacent spacing d | λ / 2 |
| Radius R | d / √2 = λ / (2√2) |
| Sampling rate f_s | 1 MHz |
| Samples per antenna K | 1024 |
| Noise | complex AWGN, power σ² = 1 per antenna |
| Reference direction | 0° |

## Geometry and angle convention

| Antenna | Angle | Position (x, y) |
|---|---|---|
| 1 | 90° | (0, R) |
| 2 | 0° | (R, 0) |
| 3 | 270° | (0, −R) |
| 4 | 180° | (−R, 0) |

Angles are in degrees, 0° on the +X axis, increasing counter-clockwise.

Steering vector:

```
a_m(θ) = exp( −j · (2π / λ) · (x_m · cos θ + y_m · sin θ) ),  m = 1..4
```

## Signal model

```
x[n] = a(θ_J) · s_J[n] + n[n],  n = 0..K−1
X = X_J + X_N   (shape 4 × 1024)
```

Jammer waveforms at baseband, t_n = n / f_s, P_J = σ² · 10^(JNR/10):

| Type | Definition |
|---|---|
| CW | √P_J · exp(j(2π · 100 kHz · t_n + φ0)) |
| Chirp | linear sawtooth sweep centred at 100 kHz: f_start = 100 kHz − B/2, f_end = 100 kHz + B/2, k = (f_end − f_start)/T, τ = t_n mod T, s = √P_J · exp(j(2π(f_start·τ + k·τ²/2) + φ0)) |
| Composite | CW with power r·P_J plus chirp with power (1 − r)·P_J, one source, independent phases |

All frequencies stay inside the Nyquist band [−500, 500) kHz.

## Scenario parameters

| Parameter | Baseline value |
|---|---|
| Jammer type | cycles CW, chirp, composite (334 / 333 / 333 for 1000 scenarios) |
| θ_J | uniform 0–360° |
| JNR | uniform 10–70 dB |
| Initial phase φ0 | uniform 0–2π |
| Chirp bandwidth B | uniform 50–700 kHz, sweep up or down with probability 0.5 |
| Chirp sweep period T | uniform 0.1–1.024 ms |
| Composite CW power ratio r | uniform 0.2–0.8 |
| Seed of scenario i | seed · 100000 + i |

Advanced mode (`--stress`, not part of the baseline): per-antenna gain error N(0, 0.5 dB) and phase
error N(0, 5°) applied to both X_J and X_N, and every even-indexed scenario has θ_J within ±10° of 0°.

## File format

One `.npz` file per scenario. With `--split`, the fields are stored in two files with the same name
under `inference/` and `ground_truth/`.

Inference (the only fields an algorithm may use):

| Field | Shape | Type | Meaning |
|---|---|---|---|
| `X` | (4, 1024) | complex64 | received signal at the 4 antennas |
| `fs` | scalar | float64 | sampling rate (Hz) |
| `antenna_positions` | (4, 2) | float64 | antenna (x, y) in metres |
| `wavelength` | scalar | float64 | λ in metres |

Ground truth (evaluation only):

| Field | Shape | Type | Meaning |
|---|---|---|---|
| `X_J` | (4, 1024) | complex64 | jammer component |
| `X_N` | (4, 1024) | complex64 | noise component |
| `s_J` | (1024,) | complex64 | jammer signal at the source |
| `theta_J` | scalar | float64 | jammer angle of arrival (degrees) |

Metadata (stored with the ground truth): `scenario_id`, `jammer_type`, `seed`, `jnr_db`,
`jammer_power`, `noise_power`, `phase0`, `f_cw`, `f_start`, `f_end`, `sweep_period`, `cw_ratio`,
`gain_err_db`, `phase_err_deg`. Unused parameters are NaN.

`manifest.json` in each dataset folder lists the global settings and the metadata of every scenario.

## Folder layout

```
data/
  baseline/   1000 baseline scenarios
  advanced/   30 advanced scenarios
  tests/      6 scenarios and expected_results.csv
    inference/A_0001.npz ...
    ground_truth/A_0001.npz ...
    manifest.json
```
