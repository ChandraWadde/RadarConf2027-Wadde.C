# Trolley-Mounted UHF/L-Band SFCW-GPR for Utility Detection

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.11+](https://img.shields.io/badge/python-3.11+-blue.svg)](https://www.python.org/downloads/)
[![GNU Radio 3.10](https://img.shields.io/badge/GNU%20Radio-3.10-orange.svg)](https://www.gnuradio.org/)
[![Conference](https://img.shields.io/badge/IEEE-RadarConf'27-green.svg)]()

![System Architecture](https://github.com/ChandraWadde/RadarConf2027-Wadde.C/blob/main/13.png)
![System Architecture](https://github.com/ChandraWadde/RadarConf2027-Wadde.C/blob/main/11.png)

Open-source hardware architecture, GNU Radio UHD transceiver flowgraphs, and real-time Python 3D imaging pipeline for a **Trolley-Mounted UHF & L-Band (0.4–2.0 GHz) Stepped-Frequency Continuous-Wave Ground-Penetrating Radar (SFCW-GPR)** developed at the **WSI & 6G Lab, SRM University-AP**.

---

## System Overview

Operating across the UHF band (0.4–1.0 GHz) and L-band (1.0–2.0 GHz, IEEE Std 521) bridges the fundamental subsurface radar trade-off between deep soil penetration (up to 1.5–2.0 m) and sub-decimeter range resolution (~4.69 cm at $\epsilon_r = 4.0$).

![System Architecture](docs/images/system_block_diagram.png)

### Key Technical Specifications

| Parameter | Specification |
| :--- | :--- |
| **Operating Frequency** | $0.4 - 2.0\text{ GHz}$ (UHF & L-Band, $B = 1.6\text{ GHz}$) |
| **Frequency Step ($\Delta f$)** | $8\text{ MHz}$ ($N = 201$ coherent tones, $20\,\mu\text{s}$ dwell/step) |
| **Sweep Time** | $4.02\text{ ms}$ (distortion-free up to $1.2\text{ m/s}$ walking speed) |
| **Range Resolution ($\Delta R$)** | $4.69\text{ cm}$ (in soil with $\epsilon_r \approx 4.0$) |
| **Max Unambiguous Range ($R_{\max}$)** | $9.38\text{ m}$ (at $\epsilon_r \approx 4.0$) |
| **SDR Platform** | NI USRP X310 (UBX-160) / NI USRP B210 |
| **Spatial Triggering** | Quadrature rotary wheel encoder ($\Delta x = 1.0\text{ cm}$) |
| **Antennas** | Bistatic ground-coupled Bowtie / Antipodal Vivaldi ($h_a = 5\text{–}15\text{ cm}$) |

![Trolley Configuration](docs/images/trolley_survey_config.png)

---

## 7-Stage Real-Time Signal Processing Pipeline

1. **Vector Calibration (`src/dsp/calibration.py`)**: SOLT / 30 dB loopback transfer function equalization ($H_{sys}(f_n)$) and direct antenna cross-talk subtraction.
2. **Clutter Suppression (`src/dsp/clutter_removal.py`)**: Singular Value Decomposition (SVD) subspace filtering removing leading singular components ($\sigma_1, \sigma_2$) corresponding to strong air-ground bounce.
3. **Windowed IFFT (`src/dsp/range_profile.py`)**: Kaiser-Bessel windowing ($\beta = 4.5$) with 4x zero-padded IFFT to synthesize high-resolution A-scans and B-scans.
4. **Blind Permittivity ($\epsilon_r$) & Depth Estimation (`src/dsp/permittivity.py`)**: Automated hyperbola-focusing sharpness maximization to estimate soil dielectric constant and true target depth $d_{est}$.
5. **Encoder-Synced 3D Kirchhoff Migration (`src/dsp/migration.py`)**: Wheel-odometry-aligned 2D/3D Kirchhoff Back-Projection focusing hyperbolic diffractions into localized scatterers.
6. **Sparse 3D C-Scan Recovery (`src/dsp/compressed_sensing.py`)**: $\ell_1$-norm FISTA (Fast Iterative Shrinkage-Thresholding Algorithm) reconstructing full 3D C-scan volumes from 50% sub-sampled multi-lane trolley swaths.
7. **Target Classification & Live UI (`src/ml/classifier.py`, `src/gui/live_dashboard.py`)**: Feature extraction and metallic vs. non-metallic (PVC/void) classification with real-time A/B/3D C-scan visualization.

---

## Repository Structure

```text
sfcw-gpr-3d-imaging/
├── docs/
│   ├── RadarConf27_Proposal.pdf          # Full IEEE RadarConf'27 proposal
│   └── images/                           # System block & trolley survey diagrams
├── src/
│   ├── sdr/
│   │   └── usrp_sfcw_controller.py       # GNU Radio 3.10 / UHD stepped-LO controller & notch filter
│   ├── hardware/
│   │   └── wheel_encoder.py              # Serial quadrature rotary wheel-encoder trigger (Δx = 1 cm)
│   ├── dsp/
│   │   ├── simulator.py                  # Synthetic 3D SFCW-GPR subsurface forward model
│   │   ├── calibration.py                # SOLT / 30 dB loopback vector calibration
│   │   ├── clutter_removal.py            # SVD subspace ground-bounce clutter filter
│   │   ├── range_profile.py              # Kaiser-windowed IFFT A-scan & B-scan generator
│   │   ├── permittivity.py               # Blind ε_r estimation via hyperbola focusing sharpness
│   │   ├── migration.py                  # 2D/3D Kirchhoff Back-Projection migration
│   │   └── compressed_sensing.py         # L1-norm FISTA sparse 3D C-scan reconstruction
│   ├── ml/
│   │   └── classifier.py                 # Metallic vs. PVC/Void target classifier
│   └── gui/
│       └── live_dashboard.py             # Real-time A-scan, B-scan & 3D C-scan dashboard
├── matlab/
│   └── sfcw_gpr_prototype.m              # MATLAB reference simulation & antenna S11 helper
├── tests/
│   └── test_pipeline.py                  # End-to-end verification tests
├── run_demo.py                           # End-to-end synthetic field survey & 3D CS demo script
├── requirements.txt                      # Python dependencies
├── LICENSE                               # MIT License
└── CITATION.cff                          # Academic citation metadata
```

---

## Quickstart

### 1. Installation

```bash
git clone https://github.com/wsi-6g-lab-srmap/sfcw-gpr-3d-imaging.git
cd sfcw-gpr-3d-imaging
pip install -r requirements.txt
```

### 2. Run End-to-End Synthetic Trolley Survey Demo

Simulate a $4.0\text{ m} \times 2.0\text{ m}$ test lane containing a buried metallic pipe ($d = 0.85\text{ m}$) and a PVC utility/void ($d = 0.55\text{ m}$) in soil ($\epsilon_r = 4.0$), and execute the full 7-stage processing pipeline including 50% sub-sampled FISTA 3D C-scan recovery:

```bash
python run_demo.py
```

### 3. Run Unit Tests

```bash
pytest tests/
```

---

## Team & Affiliation

* **Chandra Wadde** (Team Lead) — System Architecture, UHF/L-Band Antenna Design, 3D Migration (`chandra_vadde@srmap.edu.in`)
* **Rupesh Kumar** — Mentor, Faculty Advisor, WSI & 6G Lab, SRM University-AP, Amaravati, Andhra Pradesh, India

## Citation

If you use this codebase or hardware design in your research, please cite:

```bibtex
@inproceedings{wadde2027sfcwgpr,
  title={Trolley-Mounted UHF and L-Band Stepped-Frequency Ground-Penetrating Radar (SFCW-GPR) for Subsurface Object Detection and 3D Imaging},
  author={Wadde, Chandra and Kumar, Rupesh},
  booktitle={IEEE Radar Conference (RadarConf'27)},
  year={2027},
  address={Bengaluru, India}
}
```
