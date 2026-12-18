import argparse
import glob
import json
import os

import numpy as np

C = 299_792_458.0
F_RF = 1575.42e6
FS = 1.0e6
K = 1024
M = 4
F_J = 100e3
WAVELENGTH = C / F_RF
JAMMER_TYPES = ("cw", "chirp", "combined")


def antenna_positions():
    R = (WAVELENGTH / 2) / np.sqrt(2)
    return np.array([[0.0, R], [R, 0.0], [0.0, -R], [-R, 0.0]])


def steering_vector(theta_deg, pos=None, lam=WAVELENGTH):
    pos = antenna_positions() if pos is None else pos
    th = np.deg2rad(theta_deg)
    return np.exp(-1j * 2 * np.pi / lam * (pos[:, 0] * np.cos(th) + pos[:, 1] * np.sin(th)))


def _check_nyquist(f):
    if not (-FS / 2 < f < FS / 2):
        raise ValueError(f"{f / 1e3:.1f} kHz is outside the Nyquist band (-500, 500) kHz")


def cw(power, f=F_J, phase0=0.0):
    _check_nyquist(f)
    t = np.arange(K) / FS
    return np.sqrt(power) * np.exp(1j * (2 * np.pi * f * t + phase0))


def chirp(f_start, f_end, power, period, phase0=0.0):
    _check_nyquist(f_start)
    _check_nyquist(f_end)
    t = np.arange(K) / FS
    tau = np.mod(t, period)
    k = (f_end - f_start) / period
    return np.sqrt(power) * np.exp(1j * (2 * np.pi * (f_start * tau + 0.5 * k * tau ** 2) + phase0))


def make_scenario(idx, seed, stress=False, jnr_range=(10.0, 70.0), bw_range=(50e3, 700e3)):
    rng = np.random.default_rng(seed)
    jtype = JAMMER_TYPES[idx % 3]
    theta = float(rng.uniform(0.0, 360.0))
    if stress and idx % 2 == 0:
        theta = float(rng.uniform(-10.0, 10.0) % 360.0)
    jnr_db = float(rng.uniform(*jnr_range))
    noise_power = 1.0
    P = noise_power * 10 ** (jnr_db / 10)
    phase0 = float(rng.uniform(0, 2 * np.pi))
    meta = dict(f_cw=np.nan, f_start=np.nan, f_end=np.nan, sweep_period=np.nan, cw_ratio=np.nan)

    if jtype == "cw":
        s = cw(P, F_J, phase0)
        meta["f_cw"] = F_J
    else:
        B = float(rng.uniform(*bw_range))
        f0, f1 = F_J - B / 2, F_J + B / 2
        if rng.random() < 0.5:
            f0, f1 = f1, f0
        T = float(rng.uniform(0.1e-3, K / FS))
        meta.update(f_start=f0, f_end=f1, sweep_period=T)
        if jtype == "chirp":
            s = chirp(f0, f1, P, T, phase0)
        else:
            r = float(rng.uniform(0.2, 0.8))
            s = cw(r * P, F_J, phase0) + chirp(f0, f1, (1 - r) * P, T, float(rng.uniform(0, 2 * np.pi)))
            meta.update(f_cw=F_J, cw_ratio=r)

    XJ = np.outer(steering_vector(theta), s)
    XN = np.sqrt(noise_power / 2) * (rng.standard_normal((M, K)) + 1j * rng.standard_normal((M, K)))
    gain_db = phase_deg = 0.0
    if stress:
        gain_db, phase_deg = 0.5, 5.0
        g = 10 ** (rng.normal(0, gain_db, M) / 20) * np.exp(1j * np.deg2rad(rng.normal(0, phase_deg, M)))
        XJ, XN = g[:, None] * XJ, g[:, None] * XN
    return dict(XJ=XJ, XN=XN, s=s, theta=theta, jtype=jtype, jnr_db=jnr_db, P=P, noise_power=noise_power,
                phase0=phase0, gain_err_db=gain_db, phase_err_deg=phase_deg, **meta)


def scenario_arrays(sc, idx, seed):
    pos = antenna_positions()
    X = (sc["XJ"] + sc["XN"]).astype(np.complex64)
    inference = dict(X=X, fs=np.float64(FS), antenna_positions=pos, wavelength=np.float64(WAVELENGTH))
    ground_truth = dict(
        X_J=sc["XJ"].astype(np.complex64), X_N=sc["XN"].astype(np.complex64),
        s_J=sc["s"].astype(np.complex64), theta_J=np.float64(sc["theta"]),
    )
    metadata = dict(
        scenario_id=np.int64(idx + 1), jammer_type=np.str_(sc["jtype"]), seed=np.int64(seed),
        jnr_db=np.float64(sc["jnr_db"]), jammer_power=np.float64(sc["P"]),
        noise_power=np.float64(sc["noise_power"]), phase0=np.float64(sc["phase0"]),
        f_cw=np.float64(sc["f_cw"]), f_start=np.float64(sc["f_start"]), f_end=np.float64(sc["f_end"]),
        sweep_period=np.float64(sc["sweep_period"]), cw_ratio=np.float64(sc["cw_ratio"]),
        gain_err_db=np.float64(sc["gain_err_db"]), phase_err_deg=np.float64(sc["phase_err_deg"]),
    )
    compat = dict(positions=pos, f_rf=np.float64(F_RF))
    return inference, ground_truth, metadata, compat


def generate_dataset(out="dataset_A", n=1000, seed=2026, team="A", stress=False, split=False,
                     jnr_min=10.0, jnr_max=70.0):
    os.makedirs(out, exist_ok=True)
    if split:
        os.makedirs(os.path.join(out, "inference"), exist_ok=True)
        os.makedirs(os.path.join(out, "ground_truth"), exist_ok=True)
    manifest = []
    for i in range(n):
        s = seed * 100000 + i
        sc = make_scenario(i, s, stress, (jnr_min, jnr_max))
        inf, gt, meta, compat = scenario_arrays(sc, i, s)
        name = f"{team}_{i + 1:04d}.npz"
        if split:
            np.savez_compressed(os.path.join(out, "inference", name), **inf, scenario_id=meta["scenario_id"])
            np.savez_compressed(os.path.join(out, "ground_truth", name), **gt, **meta)
        else:
            np.savez_compressed(os.path.join(out, name), **inf, **gt, **meta, **compat)
        manifest.append({k: (v.item() if hasattr(v, "item") else v) for k, v in meta.items()}
                        | {"file": name, "theta_J": sc["theta"]})
    with open(os.path.join(out, "manifest.json"), "w", encoding="utf-8") as fh:
        json.dump(dict(baseline="CRPA Adaptive Beamforming - Baseline v1.0",
                       fs=FS, K=K, M=M, f_rf=F_RF, wavelength=WAVELENGTH, seed=seed, n=n,
                       stress=stress, jnr_range_db=[jnr_min, jnr_max], scenarios=manifest),
                  fh, indent=1, default=float)
    print(f"Generated {n} scenarios in '{out}'" + (" (split: inference / ground_truth)" if split else ""))


def check_file(path, gt_path=None):
    errs = []
    with np.load(path, allow_pickle=False) as z:
        d = {k: z[k] for k in z.files}
    if gt_path:
        with np.load(gt_path, allow_pickle=False) as z:
            d.update({k: z[k] for k in z.files})
    need = {"X": (M, K), "X_J": (M, K), "X_N": (M, K), "s_J": (K,), "antenna_positions": (M, 2)}
    for k, shp in need.items():
        if k not in d:
            errs.append(f"missing {k}")
        elif d[k].shape != shp:
            errs.append(f"{k} shape {d[k].shape} != {shp}")
    for k in ("fs", "wavelength", "theta_J"):
        if k not in d:
            errs.append(f"missing {k}")
    if errs:
        return errs
    for k in ("X", "X_J", "X_N", "s_J"):
        if d[k].dtype != np.complex64:
            errs.append(f"{k} dtype {d[k].dtype}, expected complex64")
    if np.max(np.abs(d["antenna_positions"] - antenna_positions())) > 1e-9:
        errs.append("antenna_positions: wrong coordinates or order")
    X, XJ, XN = (d[k].astype(complex) for k in ("X", "X_J", "X_N"))
    if np.linalg.norm(X - XJ - XN) / np.linalg.norm(X) > 1e-5:
        errs.append("X != X_J + X_N")
    if float(d.get("gain_err_db", 0)) == 0 and float(d.get("phase_err_deg", 0)) == 0:
        ideal = np.outer(steering_vector(float(d["theta_J"])), d["s_J"].astype(complex))
        if np.linalg.norm(XJ - ideal) / np.linalg.norm(ideal) > 1e-4:
            errs.append("X_J != a(theta_J) s_J (wrong phase sign or angle convention)")
    return errs


def check_dir(folder):
    inf_dir, gt_dir = os.path.join(folder, "inference"), os.path.join(folder, "ground_truth")
    if os.path.isdir(inf_dir):
        files = sorted(glob.glob(os.path.join(inf_dir, "*.npz")))
        pairs = [(f, os.path.join(gt_dir, os.path.basename(f))) for f in files]
    else:
        pairs = [(f, None) for f in sorted(glob.glob(os.path.join(folder, "*.npz")))]
    bad = 0
    for f, g in pairs:
        e = check_file(f, g)
        if e:
            bad += 1
            print(f"[ERROR] {os.path.basename(f)}: {'; '.join(e)}")
    print(f"Checked {len(pairs)} files: {bad} with errors")
    return bad == 0


def main(argv=None):
    ap = argparse.ArgumentParser(description="CRPA anti-jamming dataset generator (Baseline v1.0)")
    ap.add_argument("--out", default="dataset_A", help="output folder")
    ap.add_argument("--n", type=int, default=1000, help="number of scenarios")
    ap.add_argument("--seed", type=int, default=2026, help="random seed")
    ap.add_argument("--team", default="A", help="file name prefix, e.g. A -> A_0001.npz")
    ap.add_argument("--stress", action="store_true", help="add channel gain/phase errors and jammers near 0 deg")
    ap.add_argument("--split", action="store_true", help="write inference/ and ground_truth/ separately")
    ap.add_argument("--jnr-min", type=float, default=10.0, help="minimum JNR in dB")
    ap.add_argument("--jnr-max", type=float, default=70.0, help="maximum JNR in dB")
    ap.add_argument("--check", metavar="FOLDER", help="only validate an existing dataset folder")
    a, _ = ap.parse_known_args(argv)
    if a.check:
        raise SystemExit(0 if check_dir(a.check) else 1)
    generate_dataset(a.out, a.n, a.seed, a.team, a.stress, a.split, a.jnr_min, a.jnr_max)


if __name__ == "__main__":
    main()
