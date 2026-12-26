# Milestone C Regression & External Correlation Report

## Primary Band (`0.1–65 GHz`, 17 pts, post-gauge-shift)
| Benchmark | Ports | Metrics (extracted from `.sNp`) | `max|S_ij−S_ji|` | `minEig(I−S^H S)` | Solve | Golden |
|---|---:|---|---:|---:|---:|---|
| `bar` | `2` | R=0.2200 Ω, L=0.1500 nH, Q_pk=36.43, SRF=>65 GHz | `0.00e+00` | `+2.39e-05` | `106 ms` | **PASS** |
| `txline` | `2` | R=0.4576 Ω, L=0.1322 nH, Q_pk=11.66, SRF=>65 GHz | `0.00e+00` | `+5.62e-05` | `377 ms` | **PASS** |
| `ind1t` | `2` | R=1.0979 Ω, L=0.5283 nH, Q_pk=24.82, SRF=>65 GHz | `0.00e+00` | `+1.71e-04` | `1437 ms` | **PASS** |
| `ind2t` | `2` | R=1.8542 Ω, L=1.5139 nH, Q_pk=25.81, SRF=32.15 GHz | `0.00e+00` | `+3.44e-04` | `3501 ms` | **PASS** |
| `ind_ct` | `3` | L_diff=1.7648 nH, Q_pk=25.76, SRF_Y=28.29 GHz, dR=0.184 Ω | `0.00e+00` | `+2.60e-04` | `5409 ms` | **PASS** |
| `xfmr_planar` | `4` | Lp=0.5518, Ls=0.4813, k=0.5333, IL_min=0.63 dB, SRF=54.18 GHz | `1.00e-13` | `+1.95e-05` | `4294 ms` | **PASS** |
| `xfmr_stacked` | `4` | Lp=0.4868, Ls=0.4970, k=0.7254, IL_min=0.44 dB, SRF=40.16 GHz | `1.00e-11` | `+4.85e-06` | `3349 ms` | **PASS** |
| `balun` | `4` | Lp=0.4337, Ls=0.4539, k=0.7154, IL_min=0.46 dB, SRF=43.28 GHz, bal@3.82GHz: dA=+0.12dB/dPhi=+10.6°/CMRR=20.6dB | `1.00e-14` | `+5.90e-06` | `2865 ms` | **PASS** |

## External Reference Correlation
No `--ext-dir` supplied yet. Drop matching `<bench>.s2p/.s3p/.s4p` files (openEMS, Sonnet, EMX, ADS Momentum, or de-embedded SG13G2 silicon) into a directory and run:
```bash
python3 scripts/run_milestone_c.py --ext-dir <path/to/refs>
```

## Extended W-Band Audit (`65–110 GHz`, 21 pts, ≤2.9 GHz step)
| Benchmark | `DM_min` (`1−|S_oo|²`) | `CM_min` (`1−|S_ee|²`) | 1st Non-Passive |
|---|---:|---:|---|
| `bar` | `+8.049e-02` | `-4.218e-02` | `84.6 GHz` |
| `txline` | `+1.494e-01` | `-3.811e-02` | `86.8 GHz` |
| `ind1t` | `+6.649e-02` | `+3.410e-02` | `PASS` |
| `ind2t` | `+1.149e-01` | `+3.409e-01` | `PASS` |
