import csv
import os
import numpy as np

PRE_BITS = 13
PRODUCT_BITS = 29
ACC_BITS = 36
OUTPUT_BITS = 12
Q = 15


def signed_wrap(value, bits):
    mask = (1 << bits) - 1
    val = int(value) & mask
    if val >= (1 << (bits - 1)):
        val -= (1 << bits)
    return val


def saturate(value, bits):
    maximum = (1 << (bits - 1)) - 1
    minimum = -(1 << (bits - 1))
    if value > maximum:
        return maximum
    if value < minimum:
        return minimum
    return int(value)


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


def approx_prod_truncated_val(u_val, c_val, trunc_bits):
    exact = signed_wrap(int(u_val) * int(c_val), PRODUCT_BITS)
    if trunc_bits <= 0:
        return exact
    if exact >= 0:
        trunc = (exact >> trunc_bits) << trunc_bits
    else:
        trunc = -((abs(exact) >> trunc_bits) << trunc_bits)
    return signed_wrap(trunc, PRODUCT_BITS)


def run_folded_sim(x, coeffs_41, trunc_bits=0, use_approx=False, bias_cancel_acc=0):
    x = np.asarray(x, dtype=np.int64)
    out = np.zeros(len(x), dtype=np.int16)

    for n in range(len(x)):
        acc = int(bias_cancel_acc)
        for k in range(40):
            s1 = int(x[n - k]) if (n - k) >= 0 else 0
            s2 = int(x[n - 80 + k]) if (n - 80 + k) >= 0 else 0
            u = signed_wrap(s1 + s2, PRE_BITS)
            if use_approx:
                prod = approx_prod_truncated_val(u, int(coeffs_41[k]), trunc_bits)
            else:
                prod = signed_wrap(u * int(coeffs_41[k]), PRODUCT_BITS)
            acc = signed_wrap(acc + prod, ACC_BITS)

        c_s = int(x[n - 40]) if (n - 40) >= 0 else 0
        u_c = signed_wrap(c_s, PRE_BITS)
        if use_approx:
            c_prod = approx_prod_truncated_val(u_c, int(coeffs_41[40]), trunc_bits)
        else:
            c_prod = signed_wrap(u_c * int(coeffs_41[40]), PRODUCT_BITS)
        acc = signed_wrap(acc + c_prod, ACC_BITS)

        rounded = signed_wrap(acc + (1 << 14), ACC_BITS)
        shifted = rounded >> 15
        out[n] = saturate(shifted, OUTPUT_BITS)

    return out


def compute_snr_db(ref_y, approx_y):
    ref_f = ref_y.astype(np.float64)
    err_f = (approx_y - ref_y).astype(np.float64)
    sig_pow = np.mean(ref_f ** 2)
    noise_pow = max(np.mean(err_f ** 2), 1e-15)
    return 10.0 * np.log10(max(sig_pow, 1e-15) / noise_pow)


def find_stage1_dir(project_root):
    for folder in [os.path.join(project_root, "Stage_1_Golden_Model"), project_root]:
        if os.path.exists(os.path.join(folder, "coeffs_q15.npy")) and os.path.exists(
            os.path.join(folder, "ecg_mitbih_in.hex")
        ):
            return folder
    raise FileNotFoundError("Stage 1 files not found.")


if __name__ == "__main__":
    stage2_dir = os.path.dirname(os.path.abspath(__file__))
    project_root = os.path.dirname(stage2_dir)
    stage1_dir = find_stage1_dir(project_root)

    coeffs = np.load(os.path.join(stage1_dir, "coeffs_q15.npy")).astype(np.int64)
    # Use first 4000 ECG samples for fast bit-accurate check; increase if needed
    ecg_x = read_hex12(os.path.join(stage1_dir, "ecg_mitbih_in.hex"))[:4000]

    y_exact = run_folded_sim(ecg_x, coeffs, trunc_bits=0, use_approx=False, bias_cancel_acc=0)

    print("Trunc | SNR Raw (dB) | SNR Predist+BiasCancel (dB) | Mean Bias Before | Mean Bias After")
    print("-" * 86)

    rows = []
    for t_bits in [8, 10, 12, 13, 14]:
        y_raw = run_folded_sim(ecg_x, coeffs, trunc_bits=t_bits, use_approx=True, bias_cancel_acc=0)
        snr_raw = compute_snr_db(y_exact, y_raw)
        bias_before = float(np.mean(y_raw.astype(np.float64) - y_exact.astype(np.float64)))

        # Estimate empirical bias in accumulator units and pre-distort coefficients
        # Quick 1-pass gain & bias estimate on ecg_x
        u_samples = []
        for n in range(len(ecg_x)):
            for k in range(40):
                s1 = int(ecg_x[n - k]) if (n - k) >= 0 else 0
                s2 = int(ecg_x[n - 80 + k]) if (n - 80 + k) >= 0 else 0
                u_samples.append(signed_wrap(s1 + s2, PRE_BITS))
            c_s = int(ecg_x[n - 40]) if (n - 40) >= 0 else 0
            u_samples.append(signed_wrap(c_s, PRE_BITS))
        u_arr = np.array(u_samples, dtype=np.int64)
        u_mean = np.mean(u_arr)
        u_var = np.var(u_arr)

        deltas = np.zeros(41)
        betas = np.zeros(41)
        for k in range(41):
            p_ex = np.array([signed_wrap(int(u) * int(coeffs[k]), PRODUCT_BITS) for u in u_arr])
            p_ap = np.array([approx_prod_truncated_val(int(u), int(coeffs[k]), t_bits) for u in u_arr])
            err = (p_ap - p_ex).astype(np.float64)
            e_mean = np.mean(err)
            cov = np.mean((u_arr - u_mean) * (err - e_mean))
            d = cov / u_var if u_var > 0 else 0.0
            b = e_mean - d * u_mean
            deltas[k], betas[k] = d, b

        c_pre = np.clip(np.round(coeffs - deltas), -32768, 32767).astype(np.int64)
        bias_acc_cancel = int(round(-float(np.sum(betas))))

        y_fixed = run_folded_sim(
            ecg_x, c_pre, trunc_bits=t_bits, use_approx=True, bias_cancel_acc=bias_acc_cancel
        )
        snr_fixed = compute_snr_db(y_exact, y_fixed)
        bias_after = float(np.mean(y_fixed.astype(np.float64) - y_exact.astype(np.float64)))

        print(
            f"{t_bits:5d} | {snr_raw:12.2f} | {snr_fixed:27.2f} | {bias_before:+16.3f} | {bias_after:+15.3f}"
        )
        rows.append(
            {
                "trunc_bits": t_bits,
                "snr_raw_db": round(snr_raw, 4),
                "snr_fixed_db": round(snr_fixed, 4),
                "bias_before": round(bias_before, 4),
                "bias_after": round(bias_after, 4),
            }
        )

    out_csv = os.path.join(stage2_dir, "stage2_sim_snr.csv")
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nSaved: {out_csv}")