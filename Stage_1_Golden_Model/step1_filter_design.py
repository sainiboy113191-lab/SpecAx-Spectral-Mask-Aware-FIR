import numpy as np
import matplotlib.pyplot as plt

from scipy.signal import remez, freqz

# ==========================================
# STEP 1: FILTER SPECIFICATIONS
# ==========================================

FS = 360
NUM_TAPS = 81
Q = 15

PASSBAND = 40
STOPBAND = 50

print("Designing 81-Tap FIR Filter...")

# ==========================================
# STEP 2: DESIGN FIR FILTER
# ==========================================

weights = np.logspace(-1, 3, 35)

best_filter = None
best_score = float("inf")
best_metrics = None

for weight in weights:

    try:

        h = remez(
            numtaps=NUM_TAPS,
            bands=[0, PASSBAND, STOPBAND, FS/2],
            desired=[1, 0],
            weight=[1, weight],
            fs=FS,
            maxiter=1000,
            grid_density=32
        )

        # Quantize coefficients to Q15

        q = np.clip(
            np.round(h * (2**Q)),
            -32768,
            32767
        ).astype(np.int16)

        # Frequency response of quantized filter

        frequencies, response = freqz(
            q.astype(np.float64) / (2**Q),
            worN=65536,
            fs=FS
        )

        magnitude = np.abs(response)

        pass_mask = frequencies <= PASSBAND

        stop_mask = frequencies >= STOPBAND

        pass_db = 20 * np.log10(
            np.maximum(magnitude[pass_mask], 1e-15)
        )

        stop_magnitude = np.max(magnitude[stop_mask])

        ripple = np.max(pass_db) - np.min(pass_db)

        attenuation = -20 * np.log10(
            max(stop_magnitude, 1e-15)
        )

        # Select the best candidate.
        # Prefer filters satisfying both specifications
        # and approaching the 54 dB target.

        penalty = (
            max(0, ripple - 0.5) * 1000
            + max(0, 40 - attenuation) * 1000
            + abs(attenuation - 54)
        )

        if penalty < best_score:

            best_score = penalty
            best_filter = h.copy()

            best_metrics = (
                ripple,
                attenuation
            )

    except Exception:

        continue

if best_filter is None:

    raise RuntimeError("FIR filter design failed.")

# ==========================================
# STEP 3: QUANTIZE TO SIGNED Q15
# ==========================================

coeffs_full = np.clip(
    np.round(best_filter * (2**Q)),
    -32768,
    32767
).astype(np.int16)

# ==========================================
# STEP 4: EXTRACT 41 UNIQUE COEFFICIENTS
# ==========================================

coeffs_unique = coeffs_full[:41].copy()

# Reconstruct symmetric 81 coefficients

coeffs_reconstructed = np.concatenate(
    [coeffs_unique, coeffs_unique[-2::-1]]
)

# ==========================================
# STEP 5: VERIFY SYMMETRY
# ==========================================

symmetry_error = np.max(
    np.abs(
        coeffs_full.astype(np.int32)
        - coeffs_full[::-1].astype(np.int32)
    )
)

print("\n===== FILTER DESIGN RESULTS =====")

print("Total taps:", len(coeffs_full))

print("Unique coefficients:", len(coeffs_unique))

print("Symmetry error:", symmetry_error)

# ==========================================
# STEP 6: SAVE COEFFICIENT FILES
# ==========================================

np.save(
    "coeffs_q15.npy",
    coeffs_unique
)

with open("coeffs_q15.mem", "w") as f:

    for value in coeffs_unique:

        hex_value = int(value) & 0xFFFF

        f.write(f"{hex_value:04X}\n")

# ==========================================
# STEP 7: FREQUENCY RESPONSE VERIFICATION
# ==========================================

frequencies, response = freqz(
    coeffs_reconstructed.astype(np.float64) / (2**Q),
    worN=65536,
    fs=FS
)

magnitude_db = 20 * np.log10(
    np.maximum(np.abs(response), 1e-15)
)

pass_mask = frequencies <= PASSBAND

stop_mask = frequencies >= STOPBAND

passband_ripple = (
    np.max(magnitude_db[pass_mask])
    - np.min(magnitude_db[pass_mask])
)

stopband_attenuation = -np.max(
    magnitude_db[stop_mask]
)

# ==========================================
# STEP 8: DISPLAY FINAL RESULTS
# ==========================================

print("\n===== Q15 VERIFICATION =====")

print("Passband ripple:",
      passband_ripple, "dB")

print("Stopband attenuation:",
      stopband_attenuation, "dB")

print("Passband requirement:",
      passband_ripple <= 0.5)

print("Minimum stopband requirement:",
      stopband_attenuation >= 40)

print("54 dB target achieved:",
      stopband_attenuation >= 54)

print("\nFirst 41 Q15 coefficients:")

print(coeffs_unique)

# ==========================================
# STEP 9: PLOT FREQUENCY RESPONSE
# ==========================================

plt.figure(figsize=(12, 6))

plt.plot(frequencies, magnitude_db)

plt.axvline(
    40,
    linestyle="--",
    label="Passband Edge (40 Hz)"
)

plt.axvline(
    50,
    linestyle="--",
    label="Stopband Edge (50 Hz)"
)

plt.xlabel("Frequency (Hz)")

plt.ylabel("Magnitude (dB)")

plt.title("81-Tap Q15 FIR Filter Frequency Response")

plt.xlim(0, 180)

plt.ylim(-120, 5)

plt.grid()

plt.legend()

plt.tight_layout()

plt.savefig("fir_frequency_response.png")

plt.show()

# ==========================================
# STEP 10: SAVE COMPLETE COEFFICIENTS
# ==========================================

np.save(
    "coeffs_full_q15.npy",
    coeffs_reconstructed
)

print("\nSTEP 1 COMPLETED!")

print("Generated files:")

print("1. coeffs_q15.npy")
print("2. coeffs_q15.mem")
print("3. coeffs_full_q15.npy")
print("4. fir_frequency_response.png")