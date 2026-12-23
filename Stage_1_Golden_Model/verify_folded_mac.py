import numpy as np

INPUT_BITS = 12
PRE_BITS = 13
PRODUCT_BITS = 29
ACC_BITS = 36
OUTPUT_BITS = 12
NUM_TAPS = 81
UNIQUE_TAPS = 41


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


def finalize_12bit(acc_val):
    # Add 2^14, right shift by 15, saturate to signed 12-bit [-2048, 2047]
    rounded = signed_wrap(acc_val + (1 << 14), ACC_BITS)
    shifted = rounded >> 15
    return saturate(shifted, OUTPUT_BITS)


def build_full_81_coeffs(coeffs_41):
    # First 40 taps (0..39), center tap (40), symmetric taps (41..80)
    first_40 = list(coeffs_41[:40])
    center = [int(coeffs_41[40])]
    mirror_40 = list(reversed(coeffs_41[:40]))
    full_81 = np.array(first_40 + center + mirror_40, dtype=np.int64)
    return full_81


def direct_fir_81(x, coeffs_41):
    x = np.asarray(x, dtype=np.int64)
    full_h = build_full_81_coeffs(coeffs_41)
    out = np.zeros(len(x), dtype=np.int16)

    for n in range(len(x)):
        acc = 0
        for m in range(NUM_TAPS):
            idx = n - m
            sample = int(x[idx]) if idx >= 0 else 0
            prod = signed_wrap(sample * int(full_h[m]), PRODUCT_BITS)
            acc = signed_wrap(acc + prod, ACC_BITS)
        out[n] = finalize_12bit(acc)

    return out


def folded_mac_81(x, coeffs_41):
    x = np.asarray(x, dtype=np.int64)
    out = np.zeros(len(x), dtype=np.int16)

    for n in range(len(x)):
        acc = 0
        for k in range(40):
            i1 = n - k
            i2 = n - 80 + k
            s1 = int(x[i1]) if i1 >= 0 else 0
            s2 = int(x[i2]) if i2 >= 0 else 0
            u = signed_wrap(s1 + s2, PRE_BITS)
            prod = signed_wrap(u * int(coeffs_41[k]), PRODUCT_BITS)
            acc = signed_wrap(acc + prod, ACC_BITS)

        c_idx = n - 40
        c_sample = int(x[c_idx]) if c_idx >= 0 else 0
        u_center = signed_wrap(c_sample, PRE_BITS)
        c_prod = signed_wrap(u_center * int(coeffs_41[40]), PRODUCT_BITS)
        acc = signed_wrap(acc + c_prod, ACC_BITS)

        out[n] = finalize_12bit(acc)

    return out


def run_case(name, x, coeffs_41):
    y_dir = direct_fir_81(x, coeffs_41)
    y_fld = folded_mac_81(x, coeffs_41)
    diff = np.abs(y_dir.astype(np.int32) - y_fld.astype(np.int32))
    mismatches = int(np.sum(diff != 0))
    max_diff = int(np.max(diff))
    status = "PASS" if (mismatches == 0 and max_diff == 0) else "FAIL"
    print(f"[{status}] {name:18s} | Mismatches: {mismatches} | Max Abs Diff: {max_diff}")


if __name__ == "__main__":
    coeffs = np.load("coeffs_q15.npy").astype(np.int64)
    assert len(coeffs) == UNIQUE_TAPS, "Expected 41 unique coefficients."

    # 1. Impulse test
    impulse = np.zeros(200, dtype=np.int16)
    impulse[0] = 2047

    # 2. Alternating min/max 12-bit test
    alt = np.array([2047 if i % 2 == 0 else -2048 for i in range(512)], dtype=np.int16)

    # 3. Random signed 12-bit test
    rng = np.random.default_rng(42)
    rand_x = rng.integers(-2048, 2048, size=1024, dtype=np.int16)

    run_case("Impulse (2047)", impulse, coeffs)
    run_case("Alternating (+/-)", alt, coeffs)
    run_case("Random 12-bit", rand_x, coeffs)

    # 4. Verify saved golden_output.npy if present
    try:
        test_in = np.load("test_input.npy")
        saved_out = np.load("golden_output.npy")
        recomputed = folded_mac_81(test_in, coeffs)
        mm = int(np.sum(recomputed != saved_out))
        md = int(np.max(np.abs(recomputed.astype(np.int32) - saved_out.astype(np.int32))))
        print(f"[{'PASS' if mm == 0 and md == 0 else 'FAIL'}] Saved golden_out   | Mismatches: {mm} | Max Abs Diff: {md}")
    except FileNotFoundError:
        pass