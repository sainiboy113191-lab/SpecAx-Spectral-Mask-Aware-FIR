\# SpecAx: Spectral-Mask-Aware Approximate FIR Filtering for Wearable ECG Front-Ends



A research project focused on designing and implementing a spectrally constrained approximate FIR filter for wearable ECG front-end applications.



\## Project Overview



SpecAx explores hardware-efficient FIR filtering using spectral-mask-aware approximation techniques. The project progresses from a high-precision golden reference model to optimized approximate arithmetic and finally to Verilog RTL implementation and verification.



The primary objective is to reduce hardware computation cost while maintaining acceptable signal-processing performance.



\## Project Specifications



| Parameter | Value |

|---|---|

| Application | Wearable ECG Front-End |

| Sampling Frequency | 360 Hz |

| Filter Type | FIR Low-Pass Filter |

| Number of Taps | 81 |

| Passband | 0–40 Hz |

| Stopband | 50–180 Hz |

| Input Width | 12-bit Signed |

| Output Width | 12-bit Signed |

| Coefficient Format | Signed Q15 |

| Accumulator Width | 36-bit |

| Approximation Method | Truncated Multiplication |



\## Project Workflow



\### Stage 1 – Golden FIR Model



Folder: `Stage\_1\_Golden\_Model/`



This stage develops the reference FIR filter and establishes the baseline for later approximation.



Main files:

\- `step1\_filter\_design.py` – FIR filter design and coefficient generation.

\- `golden\_folded\_mac.py` – Folded multiply-accumulate reference model.

\- `verify\_folded\_mac.py` – Verification of the folded MAC implementation.



\### Stage 2 – Spectral-Aware Approximation



Folder: `Stage\_2\_Approximation/`



This stage investigates approximate multiplication and tap-wise truncation while maintaining the required spectral characteristics.



Main files:

\- `specax\_step2.py` – Approximation analysis.

\- `specax\_greedy.py` – Greedy tap-wise truncation optimization.

\- `specax\_step2\_sim\_check.py` – Simulation-based checking.

\- `greedy\_tap\_schedule.csv` – Selected truncation schedule.

\- `stage2\_results.csv` – Approximation performance results.

\- `stage2\_stopband\_comparison.png` – Stopband comparison graph.



\### Stage 3 – RTL Design and Verification



Folder: `Stage\_3\_RTL\_Design/`



This stage implements the approximate FIR architecture in Verilog/SystemVerilog and verifies its behavior.



Main components:



\*\*RTL\*\*

\- `folded\_fir\_approx\_mac.sv` – 81-tap folded approximate FIR architecture.

\- `coeffs\_predist\_q15.mem` – Predistorted coefficient memory.

\- `trunc\_levels.mem` – Truncation configuration.



\*\*Testbenches\*\*

\- `tb\_folded\_fir\_approx\_mac.sv`

\- `tb\_stage3\_freq\_response.sv`

\- `tb\_stage3\_impulse.sv`

\- `tb\_stage3\_spectral.sv`



\*\*Results\*\*

\- RTL frequency response data.

\- Actual RTL frequency response graph.

\- Fixed-point verification report.

\- Spectral verification report.



\## Verification Results



\### Actual RTL Spectral Verification



| Metric | Measured Result | Requirement | Status |

|---|---:|---:|---|

| Passband Ripple | 0.4205 dB | ≤ 0.5 dB | PASS |

| Stopband Attenuation | 45.7093 dB | ≥ 40 dB | PASS |



Worst stopband frequency: 136 Hz.



\### Fixed-Point Verification



| Metric | Result |

|---|---:|

| RTL vs Python Model RMSE | 0.000000 |

| Approximation SNR | 42.368958 dB |

| Correlation | 0.999974 |

| Approximation Error RMS | 1.866174 |



The zero RMSE indicates that the Python fixed-point reference model matches the RTL output for the tested white-noise input.



The approximation SNR measures the difference between the approximate implementation and the exact reference.



\## Tools and Technologies



\- Python

\- NumPy

\- SciPy

\- Matplotlib

\- Verilog / SystemVerilog

\- AMD Xilinx Vivado

\- Fixed-Point Digital Signal Processing



\## Repository Structure



```text

SpecAx\_GitHub/

│

├── README.md

│

├── Stage\_1\_Golden\_Model/

│   ├── step1\_filter\_design.py

│   ├── golden\_folded\_mac.py

│   └── verify\_folded\_mac.py

│

├── Stage\_2\_Approximation/

│   ├── specax\_step2.py

│   ├── specax\_greedy.py

│   ├── specax\_step2\_sim\_check.py

│   ├── greedy\_tap\_schedule.csv

│   ├── stage2\_results.csv

│   └── ...

│

└── Stage\_3\_RTL\_Design/

## Performance Graphs

### Stage 2 – Stopband Comparison
![Stage 2 Stopband Comparison](images/stage2_stopband_comparison.png)

### Stage 3 – Actual RTL Frequency Response
![Stage 3 RTL Frequency Response](images/stage3_actual_rtl_frequency_response.png)
