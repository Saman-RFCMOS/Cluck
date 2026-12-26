# Milestone B Validation — SG13G2 Stratified Green's LUT & Passivity Envelope

## Summary
- **Workspace tests (`cargo test --workspace`):** 35 passed, 0 failed (`em-cli`: 3, `em-common`: 4, `em-solver`: 7, `em-wasm`: 3, `gds-io`: 7, `peec-mesher`: 7, `stackup-ihp`: 4).
- **Installed LUT:** `packages/web/public/data/sg13g2_greens_v1.bin` (`3,869,532` bytes), generated with Michalski–Zheng Formulation C, Quadrant-I deformed Sommerfeld contour, safe Wynn-epsilon tail acceleration, 100-pt hybrid log/linear `rho` (`0.1–2000 µm`), and 31-pt frequency grid (`0–110 GHz`).
- **Reproducibility:** `scripts/precompute_greens.py --verify --f-max-ghz 110.0`.
- **Charge-neutral gauge shift:** Applied `+j*k_ref` in `crates/em-solver/src/kernels.rs` to cancel the constant ungrounded radiation floor on floating ports (exact zero change whenever `sum Q_j = 0`).

## Analytical & Contour-Invariance Gates (`SG13G2_300um.xml`)
| Check | 10 GHz | 65 GHz | 110 GHz |
|---|---:|---:|---:|
| PEC image `GV_err` / `GA_err` | `5.05e-7` / `5.05e-7` | `5.08e-8` / `5.08e-8` | `1.66e-5` / `1.66e-5` |
| Contour invariance (`h_frac=0.08` vs `0.25`) `dGV` / `dGA` | — | `3.16e-7` / `1.38e-6` | `2.08e-6` / `1.57e-6` |

## All 8 SG13G2 Benchmarks (`0.1–65 GHz`, 17 pts, `--check-physics`)
| Benchmark | Key RF Metrics | `max|S_ij−S_ji|` | `minEig(I−S^H S)` | Solve Time |
|---|---|---:|---:|---:|
| `bar` | `R_dc=0.2200 Ω`, `L_low=0.1500 nH`, `Q_peak=36.43 @ 43.36 GHz`, `SRF=>65 GHz` | `5.70e-14` | `+2.39e-5` | `77.6 ms` |
| `txline` | `R_dc=0.4576 Ω`, `L_low=0.1322 nH`, `Q_peak=11.66 @ 65.00 GHz`, `SRF=>65 GHz` | `2.85e-14` | `+5.62e-5` | `321.3 ms` |
| `ind1t` | `R_dc=1.0978 Ω`, `L_low=0.5283 nH`, `Q_peak=24.82 @ 28.93 GHz`, `SRF=>65 GHz` | `8.53e-14` | `+1.71e-4` | `1290.4 ms` |
| `ind2t` | `R_dc=1.8540 Ω`, `L_low=1.5139 nH`, `Q_peak=25.81 @ 8.59 GHz`, `SRF=32.15 GHz` | `1.25e-13` | `+3.44e-4` | `3641.6 ms` |
| `ind_ct` | `L_diff=1.7648 nH`, `Q_peak=25.76 @ 8.59 GHz`, `SRF_Y=28.29 GHz` | `1.33e-13` | `+2.60e-4` | `5267.2 ms` |
| `xfmr_planar` | `Lp=0.5518 nH`, `Ls=0.4813 nH`, `M=0.2749 nH`, `k=0.5333`, `IL_min=0.63 dB`, `SRF=54.18 GHz` | `1.06e-12` | `+1.95e-5` | `4227.3 ms` |
| `xfmr_stacked` | `Lp=0.4868 nH`, `Ls=0.4970 nH`, `M=0.3568 nH`, `k=0.7254`, `IL_min=0.44 dB`, `SRF=40.16 GHz` | `2.18e-12` | `+4.85e-6` | `3113.7 ms` |
| `balun` | `Lp=0.4337 nH`, `Ls=0.4539 nH`, `M=0.3174 nH`, `k=0.7154`, `IL_min=0.46 dB`, `SRF=43.28 GHz` | `8.07e-13` | `+5.90e-6` | `2932.6 ms` |

## Frequency Validity Envelope & D-Band Assessment
- **Universal verified band (`0.1–65 GHz`):** All 8 passives strictly passive in both common and differential modes.
- **Floating common-mode crossing (`~81–84 GHz`):** Above the `283.87 µm` Si quarter-wave cavity resonance (~76.5 GHz), floating 2-ports without a local return path dip slightly negative in common mode only (`bar`: `81.24→83.74 GHz`, min `−4.19e-2 @ 94.53 GHz`; `txline`: `83.74→86.32 GHz`, min `−3.80e-2 @ 91.71 GHz`, recovering above `100.44 GHz`).
- **Differential / coil band (`0.1–110 GHz`):** `bar` (`1−|S_oo|² ≥ +0.063`), `txline` (`≥ +0.145`), `ind1t` (`minEig ≥ +1.67e-4`), and `ind2t` (`minEig ≥ +3.37e-4`) remain strictly passive through `110 GHz`.
- **D-band (`110–170 GHz`) status:** Intentionally excluded (hard-gated at `110 GHz` in `crates/em-solver/src/greens.rs`). Credible D-band modeling requires vertical substrate/return-path current discretization for TM₀/TE₁ slab modes, lateral cell refinement well below `λ_Si/20`, and denser frequency sampling across cavity resonances.

## Pending Follow-Ups
- **Milestone C:** External SG13G2 reference correlation via `scripts/validate_external_ref.py --cluck ... --ref ...`.
- **Milestone D:** Web/WASM bundle rebuild once `wasm-pack` is installed.
