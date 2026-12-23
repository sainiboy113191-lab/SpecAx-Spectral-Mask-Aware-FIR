import numpy as np

def read_hex_signed(path, bits):
    a = np.loadtxt(path, dtype=str)
    a = np.array([int(v, 16) for v in a], dtype=np.int64)
    return np.where(a >= 2**(bits-1), a - 2**bits, a)

x = read_hex_signed("white_noise_in.hex", 12)
c = read_hex_signed("coeffs_predist_q15.mem", 16)
t = np.loadtxt("trunc_levels.mem", dtype=str)
t = np.array([int(v,16) for v in t], dtype=np.int64)

y_rtl = np.loadtxt(
    "stage3_fir_sim.xpr/stage3_fir_sim.sim/sim_1/behav/xsim/rtl_noise_out.txt"
).astype(np.int64)

N = len(x)
y_approx = np.zeros(N, dtype=np.int64)
y_exact = np.zeros(N, dtype=np.int64)

def trunc_prod(p, bits):
    if bits == 0:
        return p
    return (abs(p) >> bits << bits) * (-1 if p < 0 else 1)

for n in range(N):
    acc_a = 0
    acc_e = 0

    for k in range(40):
        a = int(x[n-k]) if n-k >= 0 else 0
        b = int(x[n-(80-k)]) if n-(80-k) >= 0 else 0
        pre = a + b
        p = pre * int(c[k])
        acc_e += p
        acc_a += trunc_prod(p, int(t[k]))

    centre = int(x[n-40]) if n-40 >= 0 else 0
    p = centre * int(c[40])
    acc_e += p
    acc_a += trunc_prod(p, int(t[40]))

    ya = (acc_a - 2048) >> 15
    ye = (acc_e - 2048) >> 15

    y_approx[n] = ((ya + 2048) % 4096) - 2048
    y_exact[n] = ((ye + 2048) % 4096) - 2048

err = y_exact - y_approx
rtl_err = y_approx - y_rtl

rmse = np.sqrt(np.mean(err.astype(float)**2))
signal_power = np.mean(y_exact.astype(float)**2)
error_power = np.mean(err.astype(float)**2)
snr = 10*np.log10(signal_power/(error_power+1e-12))

print("RTL vs Model RMSE:", np.sqrt(np.mean(rtl_err.astype(float)**2)))
print("Exact Reference RMS:", np.sqrt(signal_power))
print("Approximate RTL Model RMS:", np.sqrt(np.mean(y_approx.astype(float)**2)))
print("Approximation Error RMS:", rmse)
print("Approximation SNR (dB):", snr)
print("Correlation:", np.corrcoef(y_exact, y_approx)[0,1])

report = f"""Stage 3 Fixed-Point Approximation Verification
Input Samples: {N}
RTL vs Model RMSE: {np.sqrt(np.mean(rtl_err.astype(float)**2)):.6f}
Exact Reference RMS: {np.sqrt(signal_power):.6f}
Approximate Model RMS: {np.sqrt(np.mean(y_approx.astype(float)**2)):.6f}
Approximation Error RMS: {rmse:.6f}
Approximation SNR (dB): {snr:.6f}
Correlation: {np.corrcoef(y_exact, y_approx)[0,1]:.6f}
"""
open("Stage_3_Results/stage3_fixed_point_verification.txt","w").write(report)
print(report)
print("Verification report saved.")
