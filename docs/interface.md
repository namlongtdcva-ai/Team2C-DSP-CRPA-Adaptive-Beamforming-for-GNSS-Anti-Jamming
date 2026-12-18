# Interface

## Algorithm

An algorithm is a Python function:

```python
def beamform(X, info):
    ...
    return w, y
```

| Argument | Type | Content |
|---|---|---|
| `X` | complex ndarray (4, 1024) | received signal, rows ordered antenna 1..4 |
| `info` | dict | `fs` (Hz), `antenna_positions` (4, 2) in metres, `wavelength` in metres |

| Return | Type | Content |
|---|---|---|
| `w` | complex ndarray (4,) | beamforming weights |
| `y` | complex ndarray (1024,) | output signal, y[n] = w^H x[n] |

Returning only `w` is also accepted by `evaluate.py`. The function must not read ground truth fields.
The algorithm may set a module-level string `COMPLEXITY` (Big-O), which is printed in the report.
Weights do not need to be normalized; evaluation normalizes them.

Team 2C implementation: `algorithm.py`, function `beamform`, complexity O(M²K + G·M²) with G ≈ 750
angle evaluations per block.

## Evaluation

`evaluate.py` loads the inference fields, calls the algorithm, then loads the ground truth and computes:

```
w_eval  = w / ‖w‖₂
P_J,in  = mean over antennas and samples of |X_J|²
P_N,in  = mean over antennas and samples of |X_N|²
P_J,out = mean over samples of |w_eval^H X_J|²
P_N,out = mean over samples of |w_eval^H X_N|²
```

| Metric | Formula | Unit |
|---|---|---|
| Jammer suppression | 10·log10(P_J,in / P_J,out) | dB |
| Input INR | 10·log10(P_J,in / P_N,in) | dB |
| Output INR | 10·log10(P_J,out / P_N,out) | dB |
| INR improvement | Input INR − Output INR | dB |
| Null depth | −20·log10(\|w_eval^H a(θ_J)\| / max_θ \|w_eval^H a(θ)\|) | dB |
| Noise output power | P_N,out | linear |
| ‖w‖₂ before normalization | ‖w‖₂ | – |
| Response at 0° | 20·log10(\|w_eval^H a(0°)\| / max_θ \|w_eval^H a(θ)\|) | dB |
| Status | PASS if Output INR ≤ 0 dB, else FAILED | – |

Beam patterns are normalized to their maximum over 0–360° with a 0.1° step, using the ideal
steering vector.

## Outputs of `evaluate.py`

| File | Content |
|---|---|
| `console_output.txt` | power table, metrics, summaries, complexity, PASS / FAILED |
| `results.csv` | one row per scenario |
| `figures/beam_pattern_<scenario>.png` | beam pattern before and after beamforming; after beamforming with θ_J and the null |
| `figures/summary.png` | input vs output INR; INR improvement by jammer type |

Columns of `results.csv`: `scenario`, `jammer_type`, `theta_J_deg`, `P_J_in`, `P_N_in`, `P_J_out`,
`P_N_out`, `jammer_suppression_db`, `input_inr_db`, `output_inr_db`, `inr_improvement_db`,
`null_depth_db`, `noise_output_power`, `noise_output_power_db`, `w_norm_before`,
`response_0deg_db`, `status`.

## Command-line interface

`dataset_generator.py`

| Option | Default | Meaning |
|---|---|---|
| `--out` | `dataset_A` | output folder |
| `--n` | 1000 | number of scenarios |
| `--seed` | 2026 | random seed |
| `--team` | `A` | file name prefix |
| `--split` | off | write `inference/` and `ground_truth/` |
| `--stress` | off | advanced mode |
| `--jnr-min`, `--jnr-max` | 10, 70 | JNR range in dB |
| `--check FOLDER` | – | validate an existing dataset |

`evaluate.py`

| Option | Default | Meaning |
|---|---|---|
| `--data` | required | dataset folder (combined or split) |
| `--algo` | `algorithm.py:beamform` | algorithm as `file.py:function` |
| `--out` | `results` | output folder |
| `--figures` | 3 | number of example beam pattern figures |
