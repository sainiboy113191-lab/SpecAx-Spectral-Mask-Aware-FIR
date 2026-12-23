import csv
import os
import numpy as np

PRE_BITS = 13
PRODUCT_BITS = 29
ACC_BITS = 36
OUTPUT_BITS = 12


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


def run_folded_per_tap(x, coeffs_41, trunc_levels_41, use_approx=True):
    x = np.asarray(x, dtype=np.int64)
    out = np.zeros(len(x), dtype=np.int16)

    for n in range(len(x)):
        acc = 0
        for k in range(40):
            s1 = int(x[n - k]) if (n - k) >= 0 else 0
            s2 = int(x[n - 80 + k]) if (n - 80 + k) >= 0 else 0
            u = signed_wrap(s1 + s2, PRE_BITS)
            if use_approx:
                prod = approx_prod_truncated_val(u, int(coeffs_41[k]), int(trunc_levels_41[k]))
            else:
                prod = signed_wrap(u * int(coeffs_41[k]), PRODUCT_BITS)
            acc = signed_wrap(acc + prod, ACC_BITS)

        c_s = int(x[n - 40]) if (n - 40) >= 0 else 0
        u_c = signed_wrap(c_s, PRE_BITS)
        if use_approx:
            c_prod = approx_prod_truncated_val(u_c, int(coeffs_41[40]), int(trunc_levels_41[40]))
        else:
            c_prod = signed_wrap(u_c * int(coeffs_41[40]), PRODUCT_BITS)
        acc = signed_wrap(acc + c_prod, ACC_BITS)

        rounded = signed_wrap(acc + (1 << 14), ACC_BITS)
        shifted = rounded >> 15
        out[n] = saturate(shifted, OUTPUT_BITS)

    return out


def snr_db(ref_y, test_y):
    ref_f = ref_y.astype(np.float64)
    err_f = test_y.astype(np.float64) - ref_f
    return 10.0 * np.log10(max(np.mean(ref_f ** 2), 1e-15) / max(np.mean(err_f ** 2), 1e-15))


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

    coeffs_orig = np.load(os.path.join(stage1_dir, "coeffs_q15.npy")).astype(np.int64)
    ecg_x = read_hex12(os.path.join(stage1_dir, "ecg_mitbih_in.hex"))[:6000]

    sched_path = os.path.join(stage2_dir, "greedy_tap_schedule.csv")
    trunc_levels = []
    coeffs_pre = []
    with open(sched_path, "r") as f:
        for row in csv.DictReader(f):
            trunc_levels.append(int(row["selected_trunc_bits"]))
            coeffs_pre.append(int(row["predist_coeff_q15"]))

    trunc_levels = np.array(trunc_levels, dtype=np.int64)
    coeffs_pre = np.array(coeffs_pre, dtype=np.int64)

    y_exact = run_folded_per_tap(ecg_x, coeffs_orig, np.zeros(41, dtype=np.int64), use_approx=False)
    y_sched_raw = run_folded_per_tap(ecg_x, coeffs_orig, trunc_levels, use_approx=True)
    y_sched_pre = run_folded_per_tap(ecg_x, coeffs_pre, trunc_levels, use_approx=True)

    bias_raw = float(np.mean(y_sched_raw.astype(np.float64) - y_exact.astype(np.float64)))
    bias_pre = float(np.mean(y_sched_pre.astype(np.float64) - y_exact.astype(np.float64)))

    print("===== BIT-ACCURATE GREEDY SCHEDULE CHECK =====")
    print(f"Avg Truncation : {np.mean(trunc_levels):.2f} bits")
    print(f"SNR (no predist) : {snr_db(y_exact, y_sched_raw):.2f} dB")
    print(f"SNR (predist)    : {snr_db(y_exact, y_sched_pre):.2f} dB")
    print(f"Mean Bias (no pre) : {bias_raw:+.3f} LSB")
    print(f"Mean Bias (predist): {bias_pre:+.3f} LSB")