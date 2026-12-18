import argparse
import contextlib
import glob
import importlib.util
import io
import os
import sys

import numpy as np
import pandas as pd
import matplotlib

if "ipykernel" not in sys.modules:
    matplotlib.use("Agg")
import matplotlib.pyplot as plt

M = 4
K = 1024
FS = 1.0e6
F_RF = 1575.42e6
REF_DEG = 0.0
EVAL_STEP_DEG = 0.1
COMPLEXITY = "not reported"


def steer(theta_deg, pos, lam):
    th = np.deg2rad(np.atleast_1d(np.asarray(theta_deg, dtype=float)))
    A = np.exp(-1j * 2 * np.pi / lam * (np.outer(pos[:, 0], np.cos(th)) + np.outer(pos[:, 1], np.sin(th))))
    return A[:, 0] if np.ndim(theta_deg) == 0 else A


def _system(info):
    pos = np.asarray(info.get("antenna_positions", info.get("positions")), dtype=float)
    return pos, float(info["wavelength"])


INFERENCE_FIELDS = ("X", "fs", "antenna_positions", "positions", "wavelength")
GT_FIELDS = ("X_J", "X_N", "s_J", "theta_J", "jammer_type", "jnr_db")


def list_scenarios(folder):
    inf_dir, gt_dir = os.path.join(folder, "inference"), os.path.join(folder, "ground_truth")
    if os.path.isdir(inf_dir):
        files = sorted(glob.glob(os.path.join(inf_dir, "*.npz")))
        return [(f, os.path.join(gt_dir, os.path.basename(f))) for f in files]
    return [(f, f) for f in sorted(glob.glob(os.path.join(folder, "*.npz")))]


def load_inference(path):
    with np.load(path, allow_pickle=False) as z:
        d = {k: z[k] for k in z.files if k in INFERENCE_FIELDS}
    X = d.pop("X")
    return X, {k: (float(v) if np.ndim(v) == 0 else v) for k, v in d.items()}


def load_ground_truth(path):
    with np.load(path, allow_pickle=False) as z:
        return {k: z[k] for k in z.files if k in GT_FIELDS}


def db(x):
    return float(10 * np.log10(max(x, 1e-30)))


def evaluate(w, gt, info):
    pos, lam = _system(info)
    XJ, XN = gt["X_J"].astype(complex), gt["X_N"].astype(complex)
    norm_w = float(np.linalg.norm(w))
    we = w / norm_w
    PJ_in, PN_in = float(np.mean(np.abs(XJ) ** 2)), float(np.mean(np.abs(XN) ** 2))
    PJ_out = float(np.mean(np.abs(we.conj() @ XJ) ** 2))
    PN_out = float(np.mean(np.abs(we.conj() @ XN) ** 2))
    B = np.abs(we.conj() @ steer(np.arange(0.0, 360.0, EVAL_STEP_DEG), pos, lam))
    th = float(gt["theta_J"])
    bJ = float(np.abs(we.conj() @ steer(th, pos, lam)))
    b0 = float(np.abs(we.conj() @ steer(REF_DEG, pos, lam)))
    bmax = max(float(B.max()), bJ, b0)
    inr_in, inr_out = db(PJ_in / PN_in), db(PJ_out / PN_out)
    return {
        "jammer_type": str(gt.get("jammer_type", "")),
        "theta_J_deg": th,
        "P_J_in": PJ_in, "P_N_in": PN_in, "P_J_out": PJ_out, "P_N_out": PN_out,
        "jammer_suppression_db": db(PJ_in / PJ_out),
        "input_inr_db": inr_in,
        "output_inr_db": inr_out,
        "inr_improvement_db": inr_in - inr_out,
        "null_depth_db": float(-20 * np.log10(max(bJ / bmax, 1e-15))),
        "noise_output_power": PN_out,
        "noise_output_power_db": db(PN_out),
        "w_norm_before": norm_w,
        "response_0deg_db": float(20 * np.log10(max(b0 / bmax, 1e-15))),
        "status": "PASS" if inr_out <= 0.0 else "FAILED",
    }


COLORS = {"cw": "#257de0", "chirp": "#f47230", "combined": "#00b894"}


def beam_db(w, grid, pos, lam):
    b = np.abs(np.asarray(w).conj() @ steer(grid, pos, lam))
    return 20 * np.log10(np.maximum(b / b.max(), 1e-6))


def plot_scenario(X, info, w, gt, name, path):
    pos, lam = _system(info)
    grid = np.arange(0.0, 360.0, EVAL_STEP_DEG)
    w0 = steer(REF_DEG, pos, lam)
    th = float(gt["theta_J"])
    after = beam_db(w, grid, pos, lam)
    bmax = np.abs(w.conj() @ steer(grid, pos, lam)).max()
    null_db = 20 * np.log10(max(abs(np.vdot(w, steer(th, pos, lam))) / bmax, 1e-15))
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    ax[0].plot(grid, beam_db(w0, grid, pos, lam), "--", color="#8a8a8a", lw=1.6, label="Before beamforming")
    ax[0].plot(grid, after, color="#257de0", lw=1.8, label="After beamforming")
    ax[0].set_title(f"{name}: beam pattern before and after beamforming")
    ax[1].plot(grid, after, color="#257de0", lw=1.8, label="After beamforming")
    ax[1].axvline(th, color="#d62828", lw=1.2, label=f"Jammer AoA = {th:.1f}°")
    ax[1].plot([th], [max(null_db, -138)], "o", color="#d62828", ms=8, zorder=5,
               label=f"Null depth at jammer AoA: {-null_db:.1f} dB")
    ax[1].axvline(REF_DEG, color="#00b894", lw=1.2, ls=":", label="Reference direction 0°")
    ax[1].set_title(f"{name}: beam pattern after beamforming")
    for a in ax:
        a.set_xlim(0, 360)
        a.set_ylim(-140, 5)
        a.set_xticks(range(0, 361, 45))
        a.set_xlabel("Angle (deg)")
        a.set_ylabel("Normalized beam pattern (dB)")
        a.grid(alpha=0.3)
        a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2, fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.show()
    plt.close(fig)


def plot_summary(df, path):
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    types = [t for t in ("cw", "chirp", "combined") if t in set(df.jammer_type)]
    for t in types:
        d = df[df.jammer_type == t]
        ax[0].scatter(d.input_inr_db, d.output_inr_db, s=12, alpha=0.7, color=COLORS[t], label=t)
    ax[0].axhline(0, color="#d62828", lw=1.2, label="Output INR = 0 dB")
    ax[0].set_xlabel("Input INR (dB)")
    ax[0].set_ylabel("Output INR (dB)")
    ax[0].set_title("Input INR vs output INR (all scenarios)")
    ax[0].grid(alpha=0.3)
    ax[0].legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=4, fontsize=8, frameon=False)
    data = [df[df.jammer_type == t].inr_improvement_db for t in types]
    bp = ax[1].boxplot(data, patch_artist=True, widths=0.5, medianprops={"color": "#191919", "lw": 1.5})
    ax[1].set_xticks(range(1, len(types) + 1), types)
    for patch, t in zip(bp["boxes"], types):
        patch.set_facecolor(COLORS[t])
        patch.set_alpha(0.6)
    ax[1].set_ylabel("INR improvement (dB)")
    ax[1].set_title("INR improvement by jammer type")
    ax[1].grid(alpha=0.3, axis="y")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.show()
    plt.close(fig)


def print_report(df, data_folder):
    pd.set_option("display.width", 200)
    pd.set_option("display.max_columns", 20)
    line = "-" * 100
    print(line)
    print("CRPA Adaptive Beamforming for GNSS Anti-Jamming - Evaluation (Baseline v1.0)")
    print(f"Dataset: {data_folder} | Scenarios: {len(df)} | M = {M} | K = {K} | fs = {FS / 1e6:g} MHz"
          f" | f_RF = {F_RF / 1e6:g} MHz | Reference direction: {REF_DEG:g} deg")
    print("Evaluation weights: w_eval = w / ||w||_2 | Beam pattern: normalized to its maximum, "
          f"0-360 deg, step {EVAL_STEP_DEG:g} deg")
    print(line)

    print("\n1. Power table (linear)")
    p = df[["scenario", "jammer_type", "theta_J_deg", "P_J_in", "P_N_in", "P_J_out", "P_N_out"]].copy()
    p.columns = ["Scenario", "Jammer", "theta_J (deg)", "P_J,in", "P_N,in", "P_J,out", "P_N,out"]
    print(p.head(10).to_string(index=False, float_format=lambda v: f"{v:.4g}"))

    print("\n2. Evaluation metrics")
    cols = {"scenario": "Scenario", "jammer_suppression_db": "Jammer suppression (dB)",
            "input_inr_db": "Input INR (dB)", "output_inr_db": "Output INR (dB)",
            "inr_improvement_db": "INR improvement (dB)", "null_depth_db": "Null depth (dB)",
            "noise_output_power": "Noise output power", "w_norm_before": "||w||2 before norm.",
            "response_0deg_db": "Response at 0 deg (dB)", "status": "Status"}
    print(df[list(cols)].rename(columns=cols).head(10).to_string(index=False, float_format=lambda v: f"{v:.2f}"))
    if len(df) > 10:
        print(f"... first 10 of {len(df)} scenarios shown, all scenarios are in the CSV file")

    print("\n3. Summary over all scenarios")
    keys = ["jammer_suppression_db", "input_inr_db", "output_inr_db", "inr_improvement_db", "null_depth_db",
            "noise_output_power", "w_norm_before", "response_0deg_db"]
    s = df[keys].agg(["mean", "median", "min", "max"]).T
    s.index = [cols[k] for k in keys]
    print(s.to_string(float_format=lambda v: f"{v:.2f}"))

    print("\n4. Summary by jammer type (median)")
    g = df.groupby("jammer_type")[keys].median()
    g.columns = [cols[k] for k in keys]
    print(g.T.to_string(float_format=lambda v: f"{v:.2f}"))

    print(f"\n5. Computational complexity: {COMPLEXITY}")

    n_pass = int((df.status == "PASS").sum())
    print(f"\n6. Status: PASS {n_pass} / FAILED {len(df) - n_pass} (PASS: Output INR <= 0 dB)")
    failed = df[df.status == "FAILED"]
    if len(failed):
        print(failed[["scenario", "jammer_type", "theta_J_deg", "input_inr_db", "output_inr_db"]]
              .to_string(index=False, float_format=lambda v: f"{v:.2f}"))
    print(line)


def load_algorithm(spec):
    path, _, func = spec.partition(":")
    func = func or "beamform"
    if not os.path.exists(path):
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), path)
    name = os.path.splitext(os.path.basename(path))[0]
    module_spec = importlib.util.spec_from_file_location(name, os.path.abspath(path))
    module = importlib.util.module_from_spec(module_spec)
    sys.path.insert(0, os.path.dirname(os.path.abspath(path)))
    module_spec.loader.exec_module(module)
    return getattr(module, func), getattr(module, "COMPLEXITY", "not reported")


def run_evaluation(data_folder, algo="algorithm.py:beamform", out_dir="results", n_figures=3):
    global COMPLEXITY
    fn, COMPLEXITY = load_algorithm(algo)
    pairs = list_scenarios(data_folder)
    if not pairs:
        raise SystemExit(f"No .npz files found in '{data_folder}'")
    fig_dir = os.path.join(out_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)
    rows, examples = [], {}
    for inf_path, gt_path in pairs:
        name = os.path.splitext(os.path.basename(inf_path))[0]
        X, info = load_inference(inf_path)
        out = fn(X, info)
        w = np.asarray(out[0] if isinstance(out, tuple) else out, dtype=complex).ravel()
        gt = load_ground_truth(gt_path)
        r = {"scenario": name, **evaluate(w, gt, info)}
        rows.append(r)
        if r["jammer_type"] not in examples and len(examples) < n_figures:
            examples[r["jammer_type"]] = (X, info, w, gt, name)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(out_dir, "results.csv"), index=False)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        print_report(df, data_folder)
    print(buf.getvalue(), end="")
    with open(os.path.join(out_dir, "console_output.txt"), "w", encoding="utf-8") as fh:
        fh.write(buf.getvalue())
    for t, (X, info, w, gt, name) in examples.items():
        plot_scenario(X, info, w, gt, f"{name} ({t})", os.path.join(fig_dir, f"beam_pattern_{name}.png"))
    plot_summary(df, os.path.join(fig_dir, "summary.png"))
    print(f"Saved: {out_dir}/results.csv, {out_dir}/console_output.txt, figures in '{fig_dir}/'")
    return df


def main(argv=None):
    ap = argparse.ArgumentParser(description="CRPA anti-jamming evaluation (Baseline v1.0)")
    ap.add_argument("--data", required=True, help="dataset folder (combined or inference/ + ground_truth/)")
    ap.add_argument("--algo", default="algorithm.py:beamform", help="algorithm as file.py:function")
    ap.add_argument("--out", default="results", help="output folder")
    ap.add_argument("--figures", type=int, default=3, help="number of example beam pattern figures")
    a, _ = ap.parse_known_args(argv)
    run_evaluation(a.data, a.algo, a.out, a.figures)


if __name__ == "__main__":
    main()
