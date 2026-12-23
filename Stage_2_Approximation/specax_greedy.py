import csv
import os
import numpy as np
from scipy.signal import freqz

PRE_BITS = 13
PRODUCT_BITS = 29
Q = 15
FS = 360
LEVELS = [0, 8, 10, 12, 13, 14]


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


def characterize_all_taps(u_vals, pmf, coeffs_41):
    # char_table[k][lvl_idx] = (delta, beta, var_r)
    char_table = np.zeros((41, len(LEVELS), 3), dtype=np.float64)
    u_f = u_vals.astype(np.float64)
    w = pmf.astype(np.float64)
    u_mean = np.sum(w * u_f)
    var_u = np.sum(w * (u_f - u_mean) ** 2)

    for k in range(41):
        c_val = int(coeffs_41[k])
        p_exact = np.array(
            [signed_wrap(int(u) * c_val, PRODUCT_BITS) for u in u_vals],
            dtype=np.int64,
        )
        for idx, t_bits in enumerate(LEVELS):
            p_approx = approx_prod_truncated(u_vals, c_val, t_bits)
            err = (p_approx - p_exact).astype(np.float64)
            e_mean = np.sum(w * err)
            cov_ue = np.sum(w * (u_f - u_mean) * (err - e_mean))
            delta = cov_ue / var_u if var_u > 0 else 0.0
            beta = e_mean - delta * u_mean
            residual = err - (delta * u_f + beta)
            var_r = np.sum(w * (residual ** 2))
            char_table[k, idx] = (delta, beta, var_r)

    return char_table


def evaluate_schedule(coeffs_41, lvl_indices, char_table, sigma_x):
    deltas = np.array([char_table[k, lvl_indices[k], 0] for k in range(41)])
    var_rs = np.array([char_table[k, lvl_indices[k], 2] for k in range(41)])

    c_pre = np.clip(np.round(coeffs_41 - deltas), -32768, 32767)
    c_eff = c_pre + deltas

    h_ref = (
        np.concatenate([coeffs_41[:40], [coeffs_41[40]], coeffs_41[:40][::-1]])
        / (2.0 ** Q)
    )
    h_eff = (
        np.concatenate([c_eff[:40], [c_eff[40]], c_eff[:40][::-1]])
        / (2.0 ** Q)
    )

    w_hz, h_freq = freqz(h_eff, worN=4096, fs=FS)
    _, h_ref_freq = freqz(h_ref, worN=4096, fs=FS)
    mag = np.abs(h_freq)

    pass_mask = (w_hz >= 0.0) & (w_hz <= 40.0)
    stop_mask = (w_hz >= 50.0) & (w_hz <= 180.0)

    ap_db = 20.0 * np.log10(np.max(mag[pass_mask]) / np.min(mag[pass_mask]))
    total_var_r = np.sum(var_rs) / (2.0 ** (2 * Q))
    noise_floor_term = total_var_r / max(sigma_x ** 2, 1e-12)

    max_stop_power = np.max(mag[stop_mask] ** 2) + noise_floor_term
    as_eff_db = -10.0 * np.log10(max(max_stop_power, 1e-15))

    # Approximate model SNR: signal power vs (gain error power + residual noise power)
    sig_pow = np.mean(np.abs(h_ref_freq) ** 2) * (sigma_x ** 2)
    gain_err_pow = np.mean(np.abs(h_freq - h_ref_freq) ** 2) * (sigma_x ** 2)
    snr_model_db = 10.0 * np.log10(max(sig_pow, 1e-15) / max(gain_err_pow + total_var_r, 1e-15))

    avg_trunc_bits = float(np.mean([LEVELS[i] for i in lvl_indices]))
    return ap_db, as_eff_db, snr_model_db, avg_trunc_bits, c_pre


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
    ecg_x = read_hex12(os.path.join(stage1_dir, "ecg_mitbih_in.hex"))

    u_vals, pmf = compute_operand_pmf(ecg_x)
    sigma_x = float(np.std(ecg_x))
    char_table = characterize_all_taps(u_vals, pmf, coeffs)

    # Greedy allocation under specs: Ap <= 0.5 dB, As_eff >= 40.0 dB, SNR_model >= 40.5 dB
    lvl_indices = [0] * 41
    ap_cur, as_cur, snr_cur, avg_t, c_pre_cur = evaluate_schedule(coeffs, lvl_indices, char_table, sigma_x)

    while True:
        best_move = None
        best_score = -1.0

        for k in range(41):
            nxt = lvl_indices[k] + 1
            if nxt >= len(LEVELS):
                continue
            cand = list(lvl_indices)
            cand[k] = nxt
            ap_n, as_n, snr_n, avg_t_n, _ = evaluate_schedule(coeffs, cand, char_table, sigma_x)

            if ap_n <= 0.5 and as_n >= 40.0 and snr_n >= 40.5:
                gain_bits = LEVELS[nxt] - LEVELS[lvl_indices[k]]
                # Score rewards higher truncated bit savings while keeping healthy margin
                margin_bonus = max(as_n - 40.0, 0.0) + max(snr_n - 40.5, 0.0)
                score = gain_bits * (1.0 + 0.05 * margin_bonus)
                if score > best_score:
                    best_score = score
                    best_move = (k, nxt, ap_n, as_n, snr_n, avg_t_n)

        if best_move is None:
            break

        k_sel, nxt_sel, ap_cur, as_cur, snr_cur, avg_t = best_move
        lvl_indices[k_sel] = nxt_sel

    _, _, _, _, c_pre_final = evaluate_schedule(coeffs, lvl_indices, char_table, sigma_x)

    print("===== SPEC-AX GREEDY ALLOCATION SUMMARY =====")
    print(f"Avg Truncated Bits / Tap : {avg_t:.2f} / 29 bits")
    print(f"Predicted Passband Ap    : {ap_cur:.3f} dB (target <= 0.500 dB)")
    print(f"Predicted Stopband As_eff: {as_cur:.2f} dB (target >= 40.00 dB)")
    print(f"Predicted Model SNR      : {snr_cur:.2f} dB (target >= 40.50 dB)")

    schedule_csv = os.path.join(stage2_dir, "greedy_tap_schedule.csv")
    with open(schedule_csv, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=["tap_k", "selected_trunc_bits", "orig_coeff_q15", "predist_coeff_q15"],
        )
        writer.writeheader()
        for k in range(41):
            writer.writerow(
                {
                    "tap_k": k,
                    "selected_trunc_bits": LEVELS[lvl_indices[k]],
                    "orig_coeff_q15": int(coeffs[k]),
                    "predist_coeff_q15": int(c_pre_final[k]),
                }
            )

    print(f"Saved tap schedule to: {schedule_csv}")