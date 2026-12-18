# Usage

## Requirements

Python 3.10 or newer.

```
pip install -r requirements.txt
```

## Generate data

```
python dataset_generator.py --out data/baseline --n 1000 --seed 2026 --team A --split
python dataset_generator.py --out data/advanced --n 30 --seed 2026 --team S --stress --split
python dataset_generator.py --out data/tests --n 6 --seed 2026 --team T --split
python dataset_generator.py --check data/baseline
```

The same seed and options always reproduce the same files. Generating 1000 scenarios takes a few
seconds and about 90 MB of disk space.

## Evaluate the team algorithm

```
python evaluate.py --data data/baseline --out artifacts/baseline_eval
python evaluate.py --data data/advanced --out artifacts/advanced_eval
```

Expected results on `data/baseline`: median INR improvement ≈ 81.7 dB, median null depth ≈ 87 dB,
PASS 1000 / 1000. Runtime is under 10 seconds for 1000 scenarios.

## Quick regression check

```
python evaluate.py --data data/tests --out results_tests --figures 0
```

Compare `results_tests/results.csv` with `data/tests/expected_results.csv`.

## Cross-evaluation

Evaluate another team's algorithm on any dataset that follows the baseline:

```
python evaluate.py --data path/to/their_dataset --algo path/to/their_algorithm.py:beamform --out results_cross
```

Their function must accept `(X, info)` and return `w` or `(w, y)` (see `interface.md`).

## Notebooks (Colab, Kaggle, Jupyter)

Run the scripts with `!` in a cell:

```
!python dataset_generator.py --out data/baseline --n 1000 --seed 2026 --team A --split
!python evaluate.py --data data/baseline --out artifacts/baseline_eval
```

Or import and call `main([...])` with a list of arguments.
