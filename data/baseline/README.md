# Baseline dataset

1000 scenarios following Baseline v1.0: UCA M = 4, f_RF = 1575.42 MHz, f_s = 1 MHz, K = 1024,
one jammer (CW at +100 kHz, chirp centred at 100 kHz, or composite) plus complex AWGN.
Jammer types cycle CW, chirp, composite (334 / 333 / 333). θ_J uniform 0–360°, JNR uniform 10–70 dB,
noise power 1. Generated with:

python dataset_generator.py --out baseline --n 1000 --seed 2026 --team A --split
