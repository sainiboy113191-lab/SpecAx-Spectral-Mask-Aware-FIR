
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# ==========================================
# STAGE 3: RTL SPECTRAL ANALYSIS
# ==========================================

BASE = Path(r"C:\Users\R\OneDrive\Desktop\Reasearch_project")

INPUT_FILE = BASE / "tone_sweep_in.hex"

OUTPUT_FILE = (
    BASE
    / "Stage_3_RTL_Design"
    / "stage3_fir_sim.xpr"
    / "stage3_fir_sim.sim"
    / "sim_1"
    / "behav"
    / "xsim"
    / "rtl_tone_out.txt"
)

FS = 360  # Sampling frequency in Hz
TRANSIENT = 80


# ==========================================
# READ SIGNED 12-BIT HEX INPUT
# ==========================================

def read_hex_signed12(filename):
    values = []

    with open(filename, "r") as f:
        for line in f:
            line = line.strip()

            if not line:
                continue

            v = int(line, 16)

            if v >= 2048:
                v -= 4096

            values.append(v)

    return np.array(values, dtype=np.int32)


# ==========================================
# LOAD INPUT AND RTL OUTPUT
# ==========================================

x = read_hex_signed12(INPUT_FILE)
y = np.loadtxt(OUTPUT_FILE, dtype=np.int32)

print("Input samples:", len(x))
print("RTL output samples:", len(y))

if len(x) != len(y):
    raise ValueError("Input and RTL output lengths do not match!")

# Remove initial filter transient
x = x[TRANSIENT:]
y = y[TRANSIENT:]

N = min(len(x), len(y))

x = x[:N].astype(float)
y = y[:N].astype(float)


# ==========================================
# TIME DOMAIN PLOT
# ==========================================

plt.figure(figsize=(12, 5))

plt.plot(x[:1000], label="Input")
plt.plot(y[:1000], label="RTL Output")

plt.title("Tone Sweep - Time Domain")
plt.xlabel("Sample")
plt.ylabel("Amplitude")

plt.legend()
plt.grid()

plt.savefig(BASE / "stage3_tone_time.png")
plt.show()


# ==========================================
# FFT SPECTRAL PLOT
# ==========================================

window = np.hanning(N)

X = np.fft.rfft(x * window)
Y = np.fft.rfft(y * window)

freq = np.fft.rfftfreq(N, d=1 / FS)

X_db = 20 * np.log10(np.abs(X) + 1e-12)
Y_db = 20 * np.log10(np.abs(Y) + 1e-12)

plt.figure(figsize=(12, 5))

plt.plot(freq, X_db, label="Input Spectrum")
plt.plot(freq, Y_db, label="RTL Output Spectrum")

plt.xlim(0, 180)
plt.xlabel("Frequency (Hz)")
plt.ylabel("Magnitude (dB)")

plt.title("RTL Tone Sweep Spectral Analysis")

plt.legend()
plt.grid()

plt.savefig(BASE / "stage3_tone_spectrum.png")
plt.show()


# ==========================================
# FREQUENCY-WISE GAIN ESTIMATION
# ==========================================

mag_x = np.abs(X)
mag_y = np.abs(Y)

valid = mag_x > (0.01 * np.max(mag_x))

gain_db = np.full(len(freq), np.nan)

gain_db[valid] = 20 * np.log10(
    (mag_y[valid] + 1e-12)
    /
    (mag_x[valid] + 1e-12)
)


# ==========================================
# RTL GAIN GRAPH
# ==========================================

plt.figure(figsize=(12, 5))

plt.plot(freq, gain_db)

plt.xlim(0, 180)
plt.ylim(-100, 10)

plt.xlabel("Frequency (Hz)")
plt.ylabel("RTL Gain (dB)")

plt.title("Estimated RTL Frequency Response")

plt.grid()

plt.savefig(BASE / "stage3_tone_gain.png")
plt.show()


# ==========================================
# NUMERICAL SPECTRAL METRICS
# ==========================================

passband = gain_db[
    (freq >= 1) & (freq <= 40)
]

stopband = gain_db[
    (freq >= 50) & (freq <= 180)
]

passband = passband[np.isfinite(passband)]
stopband = stopband[np.isfinite(stopband)]

print("\n========== SPECTRAL METRICS ==========")

if len(passband) > 0 and len(stopband) > 0:

    pb_min = np.min(passband)
    pb_max = np.max(passband)

    ripple = pb_max - pb_min

    stop_max = np.max(stopband)

    attenuation = -stop_max

    print(f"Passband Gain Min: {pb_min:.3f} dB")
    print(f"Passband Gain Max: {pb_max:.3f} dB")
    print(f"Passband Ripple: {ripple:.3f} dB")

    print(f"Stopband Maximum Gain: {stop_max:.3f} dB")
    print(f"Estimated Stopband Attenuation: {attenuation:.3f} dB")

else:
    print("Not enough valid spectral bins.")

print("\nGraphs saved:")
print("stage3_tone_time.png")
print("stage3_tone_spectrum.png")
print("stage3_tone_gain.png")

# ==========================================
# STEP 8: SPECTRAL PERFORMANCE METRICS
# ==========================================

import numpy as np

# Frequency bands
passband_mask = (freq >= 0) & (freq <= 40)
stopband_mask = (freq >= 50) & (freq <= 180)

# Select valid frequency bins
pb = gain_db[passband_mask]
sb = gain_db[stopband_mask]

pb = pb[np.isfinite(pb)]
sb = sb[np.isfinite(sb)]

# Passband ripple
passband_ripple = np.max(pb) - np.min(pb)

# Maximum stopband gain
stopband_max_gain = np.max(sb)

# Stopband attenuation
stopband_attenuation = -stopband_max_gain

# Results
print("\n========== STAGE 3 SPECTRAL METRICS ==========")

print(f"Passband Gain Min : {np.min(pb):.3f} dB")
print(f"Passband Gain Max : {np.max(pb):.3f} dB")
print(f"Passband Ripple  : {passband_ripple:.3f} dB")

print(f"Stopband Max Gain : {stopband_max_gain:.3f} dB")
print(f"Stopband Attenuation : {stopband_attenuation:.3f} dB")

print("=============================================")

# Save results
with open(BASE / "stage3_spectral_metrics.txt", "w") as f:
    f.write("Stage 3 Spectral Metrics\n")
    f.write(f"Passband Ripple: {passband_ripple:.3f} dB\n")
    f.write(f"Stopband Max Gain: {stopband_max_gain:.3f} dB\n")
    f.write(f"Stopband Attenuation: {stopband_attenuation:.3f} dB\n")

print("Spectral metrics saved.")

