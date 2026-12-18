# Data

Do not commit sensitive data or very large files without first discussing them with the instructor.

All datasets are reproducible from the generator with the commands below.

| Folder | Content | Command used |
|---|---|---|
| `baseline/` | 1000 baseline scenarios | `python dataset_generator.py --out baseline --n 1000 --seed 2026 --team A --split` |
| `advanced/` | 30 harder scenarios: channel gain/phase errors (0.5 dB / 5°) and jammers near 0° | `python dataset_generator.py --out advanced --n 30 --seed 2026 --team S --stress --split` |
| `tests/` | 6 scenarios and the expected results, for a quick regression check | `python dataset_generator.py --out tests --n 6 --seed 2026 --team T --split` |

Each folder has `inference/` (fields the algorithm may use: `X`, `fs`, `antenna_positions`,
`wavelength`) and `ground_truth/` (`X_J`, `X_N`, `s_J`, `theta_J` and metadata), plus `manifest.json`
with the parameters of every scenario.
