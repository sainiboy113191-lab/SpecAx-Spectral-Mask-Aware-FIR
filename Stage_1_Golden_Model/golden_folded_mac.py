import numpy as np

# ==========================================
# STEP 1: HARDWARE SPECIFICATIONS
# ==========================================

INPUT_BITS = 12
PRE_BITS = 13
COEFF_BITS = 16
PRODUCT_BITS = 29
ACC_BITS = 36
OUTPUT_BITS = 12

NUM_TAPS = 81
UNIQUE_TAPS = 41

Q = 15


# ==========================================
# STEP 2: SIGNED INTEGER WRAPPING
# ==========================================

def signed_wrap(value, bits):

    mask = (1 << bits) - 1
    value = int(value) & mask

    if value >= (1 << (bits - 1)):
        value -= (1 << bits)

    return value


# ==========================================
# STEP 3: SATURATION
# ==========================================

def saturate(value, bits):

    maximum = (1 << (bits - 1)) - 1
    minimum = -(1 << (bits - 1))

    if value > maximum:
        return maximum

    if value < minimum:
        return minimum

    return int(value)


# ==========================================
# STEP 4: LOAD Q15 COEFFICIENTS
# ==========================================

coeffs = np.load("coeffs_q15.npy")

coeffs = np.asarray(coeffs, dtype=np.int64)

if len(coeffs) != UNIQUE_TAPS:
    raise ValueError("Expected exactly 41 unique coefficients.")

for c in coeffs:
    if not -32768 <= int(c) <= 32767:
        raise ValueError("Coefficient outside signed Q15 range.")

print("41 Q15 coefficients loaded successfully.")


# ==========================================
# STEP 5: FOLDED FIR FUNCTION
# ==========================================

def golden_folded_mac(x, coeffs):

    x = np.asarray(x, dtype=np.int64)

    if np.any(x < -2048) or np.any(x > 2047):
        raise ValueError("Input must contain signed 12-bit samples.")

    output = []

    for n in range(len(x)):

        accumulator = 0

        # First 40 folded taps

        for k in range(40):

            index1 = n - k
            index2 = n - 80 + k

            sample1 = int(x[index1]) if index1 >= 0 else 0
            sample2 = int(x[index2]) if index2 >= 0 else 0

            # 13-bit signed pre-adder

            u = signed_wrap(
                sample1 + sample2,
                PRE_BITS
            )

            # 29-bit signed product

            product = signed_wrap(
                u * int(coeffs[k]),
                PRODUCT_BITS
            )

            # 36-bit signed accumulator

            accumulator = signed_wrap(
                accumulator + product,
                ACC_BITS
            )

        # Center tap k = 40

        center_index = n - 40

        center_sample = (
            int(x[center_index])
            if center_index >= 0 else 0
        )

        # Center sample must NOT be doubled

        center_u = signed_wrap(
            center_sample,
            PRE_BITS
        )

        center_product = signed_wrap(
            center_u * int(coeffs[40]),
            PRODUCT_BITS
        )

        accumulator = signed_wrap(
            accumulator + center_product,
            ACC_BITS
        )

        # Rounding

        rounded = signed_wrap(
            accumulator + (1 << 14),
            ACC_BITS
        )

        # Right shift by 15 bits

        shifted = rounded >> 15

        # 12-bit output saturation

        final_output = saturate(
            shifted,
            OUTPUT_BITS
        )

        output.append(final_output)

    return np.array(output, dtype=np.int16)


# ==========================================
# STEP 6: GENERATE TEST SIGNAL
# ==========================================

FS = 360
duration = 5

t = np.arange(
    0,
    duration,
    1 / FS
)

signal = (
    0.5 * np.sin(2 * np.pi * 10 * t)
    + 0.3 * np.sin(2 * np.pi * 30 * t)
    + 0.2 * np.sin(2 * np.pi * 50 * t)
)

test_input = np.round(
    signal * 1800
).astype(np.int16)

print("\nTest input generated.")


# ==========================================
# STEP 7: RUN GOLDEN MODEL
# ==========================================

print("\nRunning Golden Folded MAC...")

golden_output = golden_folded_mac(
    test_input,
    coeffs
)

print("Golden MAC completed.")


# ==========================================
# STEP 8: SAVE OUTPUT FILES
# ==========================================

np.savetxt(
    "golden_out.txt",
    golden_output,
    fmt="%d"
)

np.save(
    "test_input.npy",
    test_input
)

np.save(
    "golden_output.npy",
    golden_output
)


# ==========================================
# STEP 9: DISPLAY RESULTS
# ==========================================

print("\n===== GOLDEN MODEL RESULTS =====")

print("Input samples:", len(test_input))
print("Output samples:", len(golden_output))

print("Minimum output:", np.min(golden_output))
print("Maximum output:", np.max(golden_output))

print("Mean output:", np.mean(golden_output))

print("\nFirst 20 output samples:")
print(golden_output[:20])


# ==========================================
# STEP 10: COMPLETION
# ==========================================

print("\nGenerated files:")
print("1. golden_out.txt")
print("2. test_input.npy")
print("3. golden_output.npy")

print("\nSTEP 2 COMPLETED!")