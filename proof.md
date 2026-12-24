# PC-008580: Literature-Calibrated Runaway Merger Ejecta, Net Mass Loss, and Pre-Collapse Bound Mass in Metal-Poor Clusters

**Problem:** Physics Commons `PC-008580` (`PC-8580`) — *Collision ejecta and the final mass of runaway merger stars in metal-poor clusters*

**Status:** Partial computational result (replaces the ad-hoc `f = 0.1 + s + 0.4 b²` / frozen-rate / frozen-wind synthetic model with literature-calibrated collision laws allowing net mass loss, metallicity-dependent Vink 2018 VMS winds, PARSEC $Z$-dependent radii, and Heggie 1976 gravitationally focused collision rates; retains the legacy 2,048-replica archive in `data/` unchanged for comparison and auditability).

---

## 1. Calibrated Physical Ingredients (`data_calibrated/solve_calibrated.py`)

1. **Collision mass-loss laws (all allowing net mass loss $\Delta M_{\mathrm{net}} < 0$ where physically present):**
   - **González Prieto et al. (2026, ApJ 1005, 131, [arXiv:2602.10191](https://arxiv.org/abs/2602.10191), `collAIder` `data_v1.csv`, `27,720` SPH runs at $Z = 0.01\,Z_\odot$):** Calibrated Glebbeek scaling at $v_\infty = 100\;\mathrm{km\,s^{-1}}$ gives $C_{\mathrm{OLS}} = 0.1406$ and linear pericenter dependence $C(r_p / R_{\mathrm{sum}}) = 0.2570 - 0.2135\,(r_p / R_{\mathrm{sum}})$ — head-on impacts lose `2.7×` **more** mass than grazing impacts (`0.206` vs. `0.075`), the **opposite sign** of the legacy ad-hoc law $f = 0.1 + s + 0.4\,b^2$! Also retains the empirical net-mass-loss merger tail (`20 / 2,873 = 0.696%` at $100\;\mathrm{km\,s^{-1}}$; `22 / 3,072` at $10\;\mathrm{km\,s^{-1}}$).
   - **Ramírez-Galeano et al. (2025, A&A, [arXiv:2506.12132](https://arxiv.org/abs/2506.12132)):** Direct lossless 2D bilinear interpolation on all three **published `[Fe/H] = −2.00` ($Z = 0.01\,Z_\odot$) CSV grids** (`NormalMLT`: `31,412` rows, **`34.1%` net-mass-loss**; `MLT++L.I.`: `130,292` rows, `2.2%` net-mass-loss; `MLT++`: `184,436` rows, `0.02%` net-mass-loss).
   - **Rantala et al. (2026, MNRAS, [arXiv:2601.07917](https://arxiv.org/abs/2601.07917), Eq. 1):** $f_{\mathrm{loss}} = C q / (1+q)^2$ with $C = 0.30$ applied to total mass $M + m_2$ (primary + secondary loss).
2. **Metallicity-dependent VMS winds (`Vink 2018`, used by both Rantala+2026 Eq. 3 and RG25 Sec. 4.1):**
   $$\log_{10}\!\left(\frac{\dot{M}_{\mathrm{wind}}}{M_\odot\,\mathrm{yr}^{-1}}\right) = -9.13 + 2.1\,\log_{10}\!\left(\frac{M}{M_\odot}\right) + 0.74\,\log_{10}\!\left(\frac{Z}{Z_\odot}\right),$$
   integrated via sub-stepped RK2 between collisions (plus LBV cap sensitivity $\dot{M}_{\max} = 1.5\times 10^{-4}\,M_\odot\,\mathrm{yr}^{-1}$, Rantala+2026 Appendix C).
3. **Metallicity-dependent radii & gravitationally focused collision rate:**
   - **PARSEC ZAMS $R_\star(M, Z)$** from Rantala et al. (2026) Table 1 (`Z/Z_sun = 0.01`: $a = 9.588, \delta = 0.562$, $R(10^3 M_\odot) = 35.0\,R_\odot$; `Z/Z_sun = 0.10`: $a = 10.154, \delta = 0.686$, $49.2\,R_\odot$; `Z/Z_sun = 1.00`: $a = 5.793, \delta = 1.814$, $377.0\,R_\odot$). For RG25 inflated envelopes, `inflate = 60×` (capped at `2400 R_sun`, RG25 Sec. 2.2) models `NormalMLT`, `15×` models `MLT++L.I.`, and `1×` models `MLT++`.
   - **Heggie (1976) / RG25 Sec. 4.2** collision rate $\dot{N}(M) = n_*\frac{2\Sigma_0}{\sqrt{\pi l^2}}(1 + l^2 v_\infty^2)$ for both HD9-like dense cores ($\rho_h = 6.5\times 10^7\,M_\odot\,\mathrm{pc}^{-3}$, $M_{\mathrm{cl}} = 1.5\times 10^5\,M_\odot$, $R_h = 0.065\;\mathrm{pc}$) and the exact RG25 proto-GC ($N_* = 10^5$, $R_h = 0.2\;\mathrm{pc}$, $\Sigma_h = 7\times 10^5\,M_\odot\,\mathrm{pc}^{-2}$). In the segregated runaway suite (`S0r..S3c`), a finite-cluster loss-cone cap ($\lambda \le 500\,e^{-\max(0, t-0.3)/1.5}\;\mathrm{Myr}^{-1}$, cf. Rantala+2026 Fig. 10 peak gain rate $\sim 2\times 10^{-2}\,M_\odot\,\mathrm{yr}^{-1}$) prevents unphysical infinite blowup.
   - **Physically motivated companion IMFs:** Kroupa (2001) `[0.1, 120] M_sun` (RG25) and mass-segregated power laws `[1, 150]` ($\alpha = 1.7$) / `[5, 150]` ($\alpha = 1.8$).

---

## 2. Exact Published Benchmarks Reproduced

| Published benchmark | Our reproduction | Paper quote |
|---|---:|---:|
| RG25 Sec. 3.1: `30 M_sun` onto `1008.7 M_sun` (`NormalMLT`, `[Fe/H]=-2.00`) | **`141.404 M_sun`** | `141.4 M_sun` |
| Rantala+2026 Appendix A: cumulative doubling loss (`1000 → 2000 M_sun`, `C = 0.30`) | **`0.2135`** | `0.214` |
| GP26 `collAIder` (`v_inf = 100 km/s`, `Z = 0.01 Z_sun`, `n = 2,873` mergers) | `C_OLS = 0.1406`, `c_1 = −0.2135`, `nl = 0.696%` | `data_v1.csv` |

---

## 3. Calibrated PDMP Ensemble Results (All Masses in $M_\odot$, `max_mass_balance_rel < 1e-9`)

| Scenario | $\bar{N}$ | Net-loss events | $\bar{M}_{\mathrm{add}}$ | $\bar{M}_{\mathrm{acc}}$ | $\bar{M}_{\mathrm{prompt}}$ | $\bar{M}_{\mathrm{wind}}$ | $\bar{M}_f$ `[p16, p84]` | $\overline{M_p/M_{\mathrm{add}}}$ | Prompt share |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `S0_LegacyAdHoc_HD9_nh_Z0.01` | 1.9 | `0.00%` | 41.1 | 0.0 | 12.3 | 1.6 | 127.2 `[99,165]` | 0.351 | 0.686 |
| `S1_GP26_SPH_HD9_nh_Z0.01` | 2.2 | **`2.89%`** | 51.0 | 0.0 | 5.0 | 2.0 | 144.0 `[99,178]` | 0.134 | 0.521 |
| `S2_Rantala26_HD9_nh_Z0.01` | 1.9 | `0.00%` | 40.0 | 0.0 | 8.8 | 1.6 | 129.6 `[99,154]` | 0.249 | 0.654 |
| `S3_Rantala26_HD9_nh_Z0.10` | 1.7 | `0.00%` | 37.2 | 0.0 | 8.1 | 8.0 | 121.0 `[94,143]` | 0.249 | 0.348 |
| `S0r_LegacyAdHoc_Runaway_Z0.01` | 38.6 | `0.00%` | 790.3 | 0.0 | 292.8 | 15.9 | 581.6 `[222,861]` | 0.373 | 0.956 |
| `S1r_GP26_SPH_Runaway_Z0.01` | 81.2 | **`0.81%`** | 1672.5 | 0.0 | 192.7 | 98.9 | **1480.8** `[286,3555]` | **0.113** | 0.794 |
| `S2r_Rantala26_Runaway_Z0.01` | 49.5 | `0.00%` | 1042.9 | 0.0 | 282.0 | 25.5 | 835.4 `[270,1681]` | **0.261** | **0.933** |
| `S3r_Rantala26_Runaway_Z0.10` | 80.5 | `0.00%` | 1648.9 | 0.0 | 459.5 | 342.9 | 946.5 `[243,2106]` | **0.267** | **0.732** |
| `S3b_Rantala26_Runaway_Z0.01_LBV` | 58.3 | `0.00%` | 1194.6 | 0.0 | 327.3 | 27.3 | 940.0 `[270,1548]` | 0.263 | 0.938 |
| `S3c_Rantala26_Runaway_Z1.00` | 106.0 | `0.00%` | 2273.5 | 0.0 | 629.6 | 1094.7 | 649.2 `[128,1017]` | 0.267 | **0.380** |
| `S4_RG25_NormalMLT_Macc0_R60x` | 140.4 | `0.21%` | 94.3 | 0.0 | 41.0 | 134.0 | 919.3 `[831,964]` | 0.362 | 0.132 |
| **`S4b_RG25_NormalMLT_Macc0_R60x_seg`** | 62.2 | **`17.49%`** | 547.2 | 0.0 | **1235.8** | 49.0 | **262.4** `[180,331]` | **2.309** | **0.962** |
| `S5_RG25_MLTppLI_Macc0_R15x` | 54.0 | `0.12%` | 34.1 | 0.0 | 4.9 | 200.8 | 828.4 `[820,839]` | 0.055 | 0.018 |
| `S5b_RG25_MLTppLI_Macc1e-3_R15x` | 321.4 | `0.00%` | 210.3 | 5000.0 | 2.3 | 2316.0 | 3892.0 `[3867,3928]` | 0.007 | 0.001 |
| `S5c_RG25_MLTppLI_Macc1e-2_R15x` | 2693.2 | `0.00%` | 1734.3 | 50000.0 | 3.5 | 39887.5 | **12843.2** `[12810,12896]` | 0.002 | 0.000 |
| `S5d_RG25_MLTppLI_Macc1e-3_R15x_seg` | 444.6 | `0.22%` | 3622.5 | 5000.0 | 445.9 | 3714.0 | 5462.6 `[5204,5679]` | 0.123 | 0.106 |
| `S6_RG25_MLTpp_Macc1e-3_R1x` | 21.3 | `0.00%` | 10.9 | 5000.0 | 0.0 | 2223.7 | 3787.2 `[3785,3789]` | 0.000 | 0.000 |

---

## 4. Physical Conclusions & Comparison with Rantala et al. (2026) and Ramírez-Galeano et al. (2025)

1. **Legacy ad-hoc bias quantified:** On identical cluster conditions (`S0r` vs. `S1r`), the legacy law `f = 0.1 + s + 0.4 b²` **overpredicts** prompt ejecta per added solar mass by **`3.3×`** (`0.373` vs. `0.113`), **reverses** the impact-parameter sign (`+0.40` vs. `collAIder`'s `−0.2135`), **underpredicts** the mean pre-collapse bound mass by **`2.55×`** (`581.6` vs. `1,480.8 M_sun`), and **excludes net mass loss by construction**.
2. **Comparison to Rantala et al. (2026) `HD9Z1` ($Z = 0.01\,Z_\odot$) and `HD9Z2` ($Z = 0.10\,Z_\odot$):**
   - `HD9Z1`: $m_{\mathrm{gain}} = 17{,}367$, $m_{\mathrm{coll}} = 4{,}883$ (`m_coll/m_gain = 0.281`), $m_{\mathrm{wind}} = 6{,}590$ (`prompt share = 0.426`), $M_\bullet = 5{,}988\,M_\odot$.
   - `HD9Z2`: $m_{\mathrm{gain}} = 21{,}621$, $m_{\mathrm{coll}} = 6{,}144$ (`m_coll/m_gain = 0.284`), $m_{\mathrm{wind}} = 13{,}500$ (`prompt share = 0.313`), $M_\bullet = 2{,}302\,M_\odot$.
   - Our `S2r` (`0.270 = 282.0/1042.9`) and `S3r` (`0.279 = 459.5/1648.9`) reproduce Rantala et al.'s cumulative fractional ejecta **`m_coll / m_gain`** to within `1–4%` and reproduce the monotonic metallicity shift from prompt-dominated (`93.3%` at `0.01 Z_sun`, `73.2%` at `0.10 Z_sun`) to wind-dominated (`38.0%` at `1.00 Z_sun`). Their higher wind shares at `Z = 0.01, 0.10 Z_sun` arise because full `N`-body hierarchical assembly reaches `M ≈ 6,000–7,000 M_sun`, where Vink (2018) winds ($\propto M^{2.1}$) are `~43×` stronger than at `1,000 M_sun`.
3. **Comparison to Ramírez-Galeano et al. (2025) conveyor-belt & net-mass-loss histories:**
   - With `MLT++L.I.` and $\dot{M}_{\mathrm{acc}} = 10^{-2}\,M_\odot\,\mathrm{yr}^{-1}$ (`S5c`), our model reaches a pre-collapse bound mass of **`12,843 M_sun`** and total unbound mass **`39,891 M_sun`** over `5 Myr` — closely matching RG25's quoted **`~16,000 M_sun`** quasi-equilibrium mass and **`~40,000 M_sun`** maximum total mass lost.
   - Under `NormalMLT` with mass-segregated companions and no gas accretion (`S4b`), **`17.49%`** of collisions produce **net mass loss**, driving `M_prompt / M_add = 2.309` (`96.2%` prompt share!) and eroding the initial `1,000 M_sun` star down to **`262.4 M_sun`** (`[180, 331]`) — directly demonstrating the destructive-runaway regime missing from the original synthetic model.
4. **Main physical conclusion for `PC-008580`:** For metal-poor (`Z = 0.01 Z_sun`) dense clusters, the **envelope structure** (`NormalMLT` vs. `MLT++L.I.` vs. `MLT++`) and **collisional hydrodynamics** (`GP26` vs. `Rantala26`) create a **`>5×` spread in pre-collapse bound mass without accretion (`262–1,481 M_sun`)** and flip the prompt-ejecta share of total unbound mass from **`0.0%` (`MLT++`) to `96.2%` (`NormalMLT`, segregated)**.

---

## 5. Legacy Synthetic Archive (`data/`, Retained Unchanged)

All 6 compressed artifacts and `2,048` replicas in `data/` remain intact and verified by `verify.py` (exact Theorem 1–3 bounds, `global_max_mass_balance_rel = 2.600108e-06`, `max_zero_event_wind_err = 8.026824e-05 M_sun`, **12/12** fail-closed tamper tests rejected).

---

## 6. Verified References

1. M. Volonteri, M. Habouzit, and M. Colpi, *Nature Reviews Physics* **3**, 732–743 (2021), [arXiv:2110.10175](https://arxiv.org/abs/2110.10175).
2. A. Rantala et al., *FROST-CLUSTERS – III. Metallicity-dependent intermediate mass black hole formation by runaway collisions in dense star clusters*, MNRAS (2026), [arXiv:2601.07917](https://arxiv.org/abs/2601.07917).
3. L. Ramírez-Galeano et al., *Collision-induced mass loss and mass gain on an extremely massive star*, A&A (2025), [arXiv:2506.12132](https://arxiv.org/abs/2506.12132).
4. E. González Prieto et al., *Machine Learning Methods for Stellar Collisions. I. Predicting Outcomes of SPH Simulations*, ApJ **1005**, 131 (2026), [arXiv:2602.10191](https://arxiv.org/abs/2602.10191), [doi:10.3847/1538-4357/ae6585](https://doi.org/10.3847/1538-4357/ae6585).
5. C. E. Williams et al., ApJ (2026), [arXiv:2603.26872](https://arxiv.org/abs/2603.26872).
