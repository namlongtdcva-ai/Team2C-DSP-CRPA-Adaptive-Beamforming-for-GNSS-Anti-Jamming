# Artifacts

Place run results, plots, demo images, experiment logs, and other evidence here.

Do not use this folder as a replacement for source code or work logs. Each artifact should include a short description of how it was generated.

| Folder | Dataset | Command |
|---|---|---|
| `baseline_eval/` | `data/baseline` (1000 baseline scenarios) | `python evaluate.py --data data/baseline --out artifacts/baseline_eval` |
| `advanced_eval/` | `data/advanced` (30 scenarios with channel errors and jammers near 0°) | `python evaluate.py --data data/advanced --out artifacts/advanced_eval` |

Each folder contains:

- `console_output.txt`: power table, evaluation metrics, summaries, complexity and PASS / FAILED status
- `results.csv`: all metrics for every scenario
- `figures/beam_pattern_<scenario>.png`: beam pattern before and after beamforming, and after beamforming with θ_J and the null, one example per jammer type
- `figures/summary.png`: input vs output INR for all scenarios and INR improvement by jammer type

Generated with `algorithm.py` and `evaluate.py` from this repository, Python 3, numpy, scipy, pandas, matplotlib.
