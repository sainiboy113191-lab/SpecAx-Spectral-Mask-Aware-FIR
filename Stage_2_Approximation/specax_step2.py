import csv
import os
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import freqz

PRE_BITS = 13
PRODUCT_BITS = 29
Q = 15
FS = 360


def signed_wrap(value, bits):
    mask = (1 << bits) - 1
    val = int(value) & mask
    if val >= (1 << (bits - 1)):
        val -= (1 << bits)
    return val


def read_hex12(filename):
    vals = []
    with open(filename, "r") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            v = int(s, 16)
            if v >= (1 << 11):
                v -= (1 << 12)
            vals.append(v)
    return np.array(vals, dtype=np.int64)


def approx_prod_truncated(u_arr, c_val, trunc_bits):
    exact = np.array(
        [signed_wrap(int(u) * int(c_val), PRODUCT_BITS) for u in u_arr],
        dtype=np.int64,
    )
    if trunc_bits <= 0:
        return exact
    truncated = np.where(
        exact >= 0,
        (exact >> trunc_bits) << trunc_bits,
        -(((np.abs(exact).astype(np.int64)) >> trunc_bits) << trunc_bits),
    )
    return np.array([signed_wrap(v, PRODUCT_BITS) for v in truncated], dtype=np.int64)


def compute_operand_pmf(x):
    u_all = []
    for n in range(len(x)):
        for k in range(40):
            s1 = int(x[n - k]) if (n - k) >= 0 else 0
            s2 = int(x[n - 80 + k]) if (n - 80 + k) >= 0 else 0
            u_all.append(signed_wrap(s1 + s2, PRE_BITS))
        c_s = int(x[n - 40]) if (n - 40) >= 0 else 0
        u_all.append(signed_wrap(c_s, PRE_BITS))

    u_arr = np.array(u_all, dtype=np.int64)
    vals, counts = np.unique(u_arr, return_counts=True)
    pmf = counts / np.sum(counts)
    return vals, pmf


def fit_error_decomposition(u_vals, pmf, c_val, trunc_bits):
    p_exact = np.array(
        [signed_wrap(int(u) * int(c_val), PRODUCT_BITS) for u in u_vals],
        dtype=np.int64,
    )
    p_approx = approx_prod_truncated(u_vals, c_val, trunc_bits)
    err = (p_approx - p_exact).astype(np.float64)

    u_f = u_vals.astype(np.float64)
    w = pmf.astype(np.float64)

    u_mean = np.sum(w * u_f)
    e_mean = np.sum(w * err)

    cov_ue = np.sum(w * (u_f - u_mean) * (err - e_mean))
    var_u = np.sum(w * (u_f - u_mean) ** 2)

    delta = cov_ue / var_u if var_u > 0 else 0.0
    beta = e_mean - delta * u_mean

    residual = err - (delta * u_f + beta)
    var_r = np.sum(w * (residual ** 2))
    return delta, beta, var_r


def predistort_coeffs(coeffs_41, deltas_41, steps=2):
    c_prime = coeffs_41.astype(np.float64).copy()
    for _ in range(steps):
        c_prime = np.clip(np.round(coeffs_41 - deltas_41), -32768, 32767)
    return c_prime


def evaluate_metrics(c_eff_list, var_r_41, sigma_x):
    h_full = (
        np.concatenate([c_eff_list[:40], [c_eff_list[40]], c_eff_list[:40][::-1]])
        / (2.0 ** Q)
    )
    w_hz, h_freq = freqz(h_full, worN=4096, fs=FS)
    mag = np.abs(h_freq)

    pass_mask = (w_hz >= 0.0) & (w_hz <= 40.0)
    stop_mask = (w_hz >= 50.0) & (w_hz <= 180.0)

    ap_db = 20.0 * np.log10(np.max(mag[pass_mask]) / np.min(mag[pass_mask]))

    total_var_r = np.sum(var_r_41) / (2.0 ** (2 * Q))
    noise_floor_term = total_var_r / max(sigma_x ** 2, 1e-12)

    max_stop_power = np.max(mag[stop_mask] ** 2) + noise_floor_term
    as_eff_db = -10.0 * np.log10(max(max_stop_power, 1e-15))
    return ap_db, as_eff_db


def find_stage1_dir(project_root):
    candidates = [
        os.path.join(project_root, "Stage_1_Golden_Model"),
        project_root,
    ]
    for folder in candidates:
        if os.path.exists(os.path.join(folder, "coeffs_q15.npy")) and os.path.exists(
            os.path.join(folder, "ecg_mitbih_in.hex")
        ):
            return folder
    raise FileNotFoundError(
        "Could not find coeffs_q15.npy and ecg_mitbih_in.hex in Stage_1_Golden_Model or Reasearch_project."
    )


if __name__ == "__main__":
    stage2_dir = os.path.dirname(os.path.abspath(__file__))
    project_root = os.path.dirname(stage2_dir)
    stage1_dir = find_stage1_dir(project_root)

    print(f"Using Stage 1 inputs from: {stage1_dir}")
    coeffs = np.load(os.path.join(stage1_dir, "coeffs_q15.npy")).astype(np.int64)
    ecg_x = read_hex12(os.path.join(stage1_dir, "ecg_mitbih_in.hex"))

    print("Computing ECG pre-adder operand distribution...")
    u_vals, pmf = compute_operand_pmf(ecg_x)
    sigma_x = float(np.std(ecg_x))

    trunc_list = [0, 8, 10, 12, 13, 14]
    rows = []

    print("\nTrunc | Raw As_eff (dB) | Predistorted As_eff (dB) | Raw Ap (dB) | Predist Ap (dB)")
    print("-" * 82)
    for t_bits in trunc_list:
        deltas = np.zeros(41)
        betas = np.zeros(41)
        var_rs = np.zeros(41)
        for k in range(41):
            d, b, vr = fit_error_decomposition(u_vals, pmf, coeffs[k], t_bits)
            deltas[k], betas[k], var_rs[k] = d, b, vr

        ap_raw, as_raw = evaluate_metrics(coeffs + deltas, var_rs, sigma_x)
        c_pre = predistort_coeffs(coeffs, deltas, steps=2)
        ap_pre, as_pre = evaluate_metrics(c_pre + deltas, var_rs, sigma_x)

        print(
            f"{t_bits:5d} | {as_raw:15.2f} | {as_pre:24.2f} | {ap_raw:11.3f} | {ap_pre:13.3f}"
        )
        rows.append(
            {
                "trunc_bits": t_bits,
                "raw_as_eff_db": round(float(as_raw), 4),
                "predist_as_eff_db": round(float(as_pre), 4),
                "raw_ap_db": round(float(ap_raw), 4),
                "predist_ap_db": round(float(ap_pre), 4),
            }
        )

    csv_path = os.path.join(stage2_dir, "stage2_results.csv")
    with open(csv_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    raw_as_vals = [r["raw_as_eff_db"] for r in rows]
    pre_as_vals = [r["predist_as_eff_db"] for r in rows]

    plt.figure(figsize=(7, 4.2))
    plt.plot(trunc_list, raw_as_vals, marker="o", label="Raw Effective Stopband Atten.")
    plt.plot(trunc_list, pre_as_vals, marker="s", label="With Gain Pre-Distortion")
    plt.axhline(40.0, linestyle="--", color="red", label="40 dB Spec Target")
    plt.xlabel("Truncated Bits")
    plt.ylabel("Effective Stopband Attenuation (dB)")
    plt.title("Stage 2: Stopband Attenuation vs. Truncation")
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plot_path = os.path.join(stage2_dir, "stage2_stopband_comparison.png")
    plt.savefig(plot_path, dpi=200)
    plt.close()

    print(f"\nSaved outputs in:\n- {csv_path}\n- {plot_path}")