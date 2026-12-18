# Test set

6 scenarios (two of each jammer type) and `expected_results.csv` produced by `algorithm.py`.

```
python evaluate.py --data data/tests --out results_tests --figures 0
```

The metrics in `results_tests/results.csv` should match `expected_results.csv`.
