# PC-008580: Literature-Calibrated Runaway Merger Ejecta, One-Factor Ablations, and Discrepancy Audit

**Problem:** Physics Commons `PC-008580` (`PC-8580`) — *Collision ejecta and the final mass of runaway merger stars in metal-poor clusters*

**Status:** Partial computational result (revision 2). Replaces the legacy ad-hoc `f = 0.1 + s + 0.4 b²` law with literature-calibrated collision laws allowing net mass loss, Vink (2018) winds, PARSEC $Z$-dependent radii, and Heggie (1976) gravitational focusing; retains the legacy 2,048-replica archive in `data/` unchanged.

In **revision 2**, we make three substantive corrections requested in review:
1. **Explicit disclosure and sensitivity of `rate_boost = 6.0` in `S0r–S3c`:** We state plainly that `rate_boost = 6.0` in `solve_calibrated.py` is an **ad-hoc, uncalibrated multiplier** (not derived from Rantala et al. 2026) and report the full `rate_boost ∈ {1, 3, 6, 12}` sweep for `S1r`.
2. **Withdrawal of the confounded `S4b` vs. `S1r` `>5×` spread claim:** Replaced with **one-factor-at-a-time ablations** on an identical cluster, seed mass, companion IMF, `Mdot_acc = 0`, and `rate_boost = 1.0`, separating the assumed radius inflation (`1×, 15×, 60×`) from the collision mass-loss prescription. We also state explicitly that the `GP26` (`collAIder`) fit is **extrapolated beyond its `64 M_sun` SPH grid limit**.
3. **Correction of the Ramírez-Galeano et al. (2025) comparison:** All `"closely matching"` and `"exact RG25"` wording is **withdrawn**. We report `S5c` with collisions switched **OFF** alongside collisions **ON**, quantify the `~29×` merger-supply deficit and the `NormalMLT` (`Mdot_acc = 10^-4 M_sun/yr`) discrepancy, correct our revision-1 misreading of RG25's `2,400 R_sun` radius cap, and document the `~153–213×` collision-rate discrepancy between standard Heggie (1976) and RG25 `Plot5Myr.png`.

---

## 1. Calibrated Physical Ingredients and Caveats (`data_calibrated/solve_calibrated.py`)

1. **Collision mass-loss laws (allowing net mass loss $\Delta M_{\mathrm{net}} < 0$ where present):**
   - **González Prieto et al. (2026, ApJ 1005, 131, [arXiv:2602.10191](https://arxiv.org/abs/2602.10191), `collAIder` `data_v1.csv`, `27,720` SPH runs at $Z = 0.01\,Z_\odot$):** Calibrated Glebbeek scaling at $v_\infty = 100\;\mathrm{km\,s^{-1}}$ gives $C_{\mathrm{OLS}} = 0.1406$ and linear pericenter dependence $C(r_p / R_{\mathrm{sum}}) = 0.2570 - 0.2135\,(r_p / R_{\mathrm{sum}})$ — head-on impacts lose `2.7×` more than grazing impacts (`0.206` vs. `0.075`), opposite in sign to the legacy ad-hoc law $f = 0.1 + s + 0.4\,b^2$. Empirical net-mass-loss merger tail: `20 / 2,873 = 0.696%` at $100\;\mathrm{km\,s^{-1}}$. **Extrapolation caveat:** `collAIder` (Sec. 2.1) samples only `10` MS stellar masses from **`0.2` to `64 M_sun`**. Applying this fit to `M = 100–1,000+ M_sun` targets or `m_2 > 64 M_sun` companions is an **extrapolation beyond the SPH grid limit**.
   - **Ramírez-Galeano et al. (2025, A&A, [arXiv:2506.12132](https://arxiv.org/abs/2506.12132)):** Lossless 2D bilinear interpolation on all three published `[Fe/H] = −2.00` ($Z = 0.01\,Z_\odot$) CSV grids (`NormalMLT`: `31,412` rows, `34.10%` net-mass-loss; `MLT++L.I.`: `130,292` rows, `2.18%`; `MLT++`: `184,436` rows, `0.02%`; domain `m_insp ∈ [0.1, 500] M_sun`, `M_aEMS ∈ [100, ~20,000] M_sun`).
   - **Rantala et al. (2026, MNRAS, [arXiv:2601.07917](https://arxiv.org/abs/2601.07917), Eq. 1):** $f_{\mathrm{loss}} = C q / (1+q)^2$ with $C = 0.30$ applied to total mass $M + m_2$.
2. **Metallicity-dependent VMS winds (`Vink 2018`, Rantala+2026 Eq. 3 / RG25 Sec. 4.1):**
   $$\log_{10}\!\left(\frac{\dot{M}_{\mathrm{wind}}}{M_\odot\,\mathrm{yr}^{-1}}\right) = -9.13 + 2.1\,\log_{10}\!\left(\frac{M}{M_\odot}\right) + 0.74\,\log_{10}\!\left(\frac{Z}{Z_\odot}\right),$$
   integrated via sub-stepped RK2 between collisions (plus LBV cap sensitivity $\dot{M}_{\max} = 1.5\times 10^{-4}\,M_\odot\,\mathrm{yr}^{-1}$ in `S3b`).
3. **Radii, collision rates, and ad-hoc `rate_boost = 6.0`:**
   - **PARSEC ZAMS $R_\star(M, Z)$** (Rantala+2026 Table 1): `Z/Z_sun = 0.01` ($35.0\,R_\odot$ at $10^3 M_\odot$), `0.10` ($49.2\,R_\odot$), `1.00` ($377.0\,R_\odot$).
   - **Radius-proxy correction for RG25 runs:** In revision 1, we incorrectly described `2,400 R_sun` as RG25's `NormalMLT` ceiling. Directly checking RG25 Sec. 2.2 and Fig. 1(b) shows that `2,400 R_sun` and `3,000 R_sun` are the **transient peak** radii of `MLT++` and `MLT++L.I.` (which then contract to `~50–150 R_sun` at $10^3\text{–}2\times 10^4\,M_\odot$), whereas `NormalMLT` expands monotonically along the Hayashi track (`~8,000 R_sun` at $10^3 M_\odot$ to `~28,000 R_sun` at $2\times 10^4 M_\odot$). Hence `inflate = 60×` (capped at `2,400 R_sun`) and `inflate = 15×` are **simplified radius proxies**, not RG25's evolutionary $M$–$R$ tracks.
   - **Heggie (1976) / RG25 Sec. 4.2 rate:** $\dot{N}(M) = n_*\frac{2\Sigma_0}{\sqrt{\pi l^2}}(1 + l^2 v_\infty^2)$ with $l^2 = 3/(4\langle v_m^2\rangle)$, $\langle v_m^2\rangle = 1.8 \frac{3GM_{\mathrm{cl}}}{8R_h}$ (numerically identical to Binney & Tremaine's $n_*\,4\sqrt{\pi}\sigma_{1\mathrm{D}}(R_1+R_2)^2(1 + G(M+m_2)/(2\sigma_{1\mathrm{D}}^2(R_1+R_2)))$).
   - **Ad-hoc `rate_boost = 6.0` in `S0r–S3c`:** The unboosted half-mass-density HD9 setup (`S0–S3`) yields only `N ≈ 1.7–2.2` collisions in `3 Myr`. Scenarios `S0r–S3c` multiply the Heggie rate by an **ad-hoc, uncalibrated factor `rate_boost = 6.0`** (with a finite-cluster cap $\lambda \le 500\,e^{-\max(0, t-0.3)/1.5}\;\mathrm{Myr}^{-1}$) solely to elevate collision counts into the `N ≈ 39–106` runaway regime. **This multiplier has no derivation from Rantala et al. (2026)** and strongly controls final mass (Section 3.1).

---

## 2. Single-Point / Analytic Checks Reproduced

| Published check | Our value | Paper quote |
|---|---:|---:|
| RG25 Sec. 3.1 single-collision CSV lookup: `30 M_sun` onto `1008.7 M_sun` (`NormalMLT`, `[Fe/H]=-2.00`) | **`141.404 M_sun`** | `141.4 M_sun` |
| Rantala+2026 Appendix A: cumulative doubling loss (`1000 → 2000 M_sun`, `C = 0.30`) | **`0.2135`** | `0.214` |
| GP26 `collAIder` (`v_inf = 100 km/s`, `Z = 0.01 Z_sun`, `0.2–64 M_sun`, `n = 2,873` mergers) | `C_OLS = 0.1406`, `c_1 = −0.2135`, `nl = 0.696%` | `data_v1.csv` |

*(Note: `141.404 M_sun` validates our 2D interpolation of a single point on RG25's published CSV grid, not RG25's multi-collision Monte Carlo simulation; see Section 5.)*

---

## 3. Ensemble Results and `rate_boost` Sensitivity

### 3.1 `S1r` Dependence on the Ad-Hoc `rate_boost` Multiplier (`M_0 = 100 M_sun`, `Z = 0.01 Z_sun`, `3 Myr`, `record_history = True`)

| `rate_boost` | $\bar{N}$ | $\bar{M}_{\mathrm{add}}$ [$M_\odot$] | $\bar{M}_{\mathrm{prompt}}$ [$M_\odot$] | $\bar{M}_{\mathrm{wind}}$ [$M_\odot$] | $\bar{M}_f$ `[p16, p84]` [$M_\odot$] | $\overline{M_p/M_{\mathrm{add}}}$ | Prompt share | Net-loss ev. |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`1.0`** | 1.9 | 32.8 | 3.3 | 1.7 | **127.8** `[105, 144]` | 0.095 | 0.491 | 1.64% |
| **`3.0`** | 10.3 | 197.9 | 28.3 | 5.9 | **263.7** `[122, 364]` | 0.123 | 0.733 | 2.12% |
| **`6.0`** (`S1r`) | 81.2 | 1672.5 | 192.7 | 98.9 | **1480.8** `[286, 3555]` | 0.113 | 0.794 | 0.81% |
| **`12.0`** | 287.5 | 5910.6 | 711.8 | 1124.7 | **4174.1** `[3322, 4973]` | 0.120 | 0.454 | 0.65% |

Varying `rate_boost` from `1` to `12` increases mean final bound mass by **`32.7×`** (`127.8 → 4,174.1 M_sun`) and shifts prompt share non-monotonically (`0.491 → 0.794 → 0.454`) once Vink winds turn on above `~3,000 M_sun`. Thus the runaway growth reported in `S0r–S3c` depends directly on the ad-hoc `rate_boost = 6.0` choice (while `M_prompt / M_add ≈ 0.095–0.123` is comparatively insensitive to it).

### 3.2 Full 17-Scenario Table (All Masses in $M_\odot$, `max_mass_balance_rel < 1e-9`)

| Scenario | `rb` | $\bar{N}$ | Net-loss ev. | $\bar{M}_{\mathrm{add}}$ | $\bar{M}_{\mathrm{acc}}$ | $\bar{M}_{\mathrm{prompt}}$ | $\bar{M}_{\mathrm{wind}}$ | $\bar{M}_f$ `[p16, p84]` | $\overline{M_p/M_{\mathrm{add}}}$ | Prompt share |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `S0_LegacyAdHoc_HD9_nh_Z0.01` | 1 | 1.9 | `0.00%` | 41.1 | 0.0 | 12.3 | 1.6 | 127.2 `[99,165]` | 0.351 | 0.686 |
| `S1_GP26_SPH_HD9_nh_Z0.01`\* | 1 | 2.2 | `2.89%` | 51.0 | 0.0 | 5.0 | 2.0 | 144.0 `[99,178]` | 0.134 | 0.521 |
| `S2_Rantala26_HD9_nh_Z0.01` | 1 | 1.9 | `0.00%` | 40.0 | 0.0 | 8.8 | 1.6 | 129.6 `[99,154]` | 0.249 | 0.654 |
| `S3_Rantala26_HD9_nh_Z0.10` | 1 | 1.7 | `0.00%` | 37.2 | 0.0 | 8.1 | 8.0 | 121.0 `[94,143]` | 0.249 | 0.348 |
| `S0r_LegacyAdHoc_Runaway_Z0.01` | **6** | 38.6 | `0.00%` | 790.3 | 0.0 | 292.8 | 15.9 | 581.6 `[222,861]` | 0.373 | 0.956 |
| `S1r_GP26_SPH_Runaway_Z0.01`\* | **6** | 81.2 | `0.81%` | 1672.5 | 0.0 | 192.7 | 98.9 | 1480.8 `[286,3555]` | 0.113 | 0.794 |
| `S2r_Rantala26_Runaway_Z0.01` | **6** | 49.5 | `0.00%` | 1042.9 | 0.0 | 282.0 | 25.5 | 835.4 `[270,1681]` | 0.261 | 0.933 |
| `S3r_Rantala26_Runaway_Z0.10` | **6** | 80.5 | `0.00%` | 1648.9 | 0.0 | 459.5 | 342.9 | 946.5 `[243,2106]` | 0.267 | 0.732 |
| `S3b_Rantala26_Runaway_Z0.01_LBV` | **6** | 58.3 | `0.00%` | 1194.6 | 0.0 | 327.3 | 27.3 | 940.0 `[270,1548]` | 0.263 | 0.938 |
| `S3c_Rantala26_Runaway_Z1.00` | **6** | 106.0 | `0.00%` | 2273.5 | 0.0 | 629.6 | 1094.7 | 649.2 `[128,1017]` | 0.267 | 0.380 |
| `S4_RG25_NormalMLT_Macc0_R60x` | 1 | 140.4 | `0.21%` | 94.3 | 0.0 | 41.0 | 134.0 | 919.3 `[831,964]` | 0.362 | 0.132 |
| `S4b_RG25_NormalMLT_Macc0_R60x_seg` | 1 | 62.2 | `17.49%` | 547.2 | 0.0 | 1235.8 | 49.0 | 262.4 `[180,331]` | 2.309 | 0.962 |
| `S5_RG25_MLTppLI_Macc0_R15x` | 1 | 54.0 | `0.12%` | 34.1 | 0.0 | 4.9 | 200.8 | 828.4 `[820,839]` | 0.055 | 0.018 |
| `S5b_RG25_MLTppLI_Macc1e-3_R15x` | 1 | 321.4 | `0.00%` | 210.3 | 5000.0 | 2.3 | 2316.0 | 3892.0 `[3867,3928]` | 0.007 | 0.001 |
| `S5c_RG25_MLTppLI_Macc1e-2_R15x` | 1 | 2693.2 | `0.00%` | 1734.3 | 50000.0 | 3.5 | 39887.5 | 12843.2 `[12810,12896]` | 0.002 | 0.000 |
| `S5d_RG25_MLTppLI_Macc1e-3_R15x_seg` | 1 | 444.6 | `0.22%` | 3622.5 | 5000.0 | 445.9 | 3714.0 | 5462.6 `[5204,5679]` | 0.123 | 0.106 |
| `S6_RG25_MLTpp_Macc1e-3_R1x` | 1 | 21.3 | `0.00%` | 10.9 | 5000.0 | 0.0 | 2223.7 | 3787.2 `[3785,3789]` | 0.000 | 0.000 |

\*`GP26_SPH` extrapolates the `0.2–64 M_sun` `collAIder` fit to targets and companions above `64 M_sun`.

---

## 4. One-Factor-at-a-Time Ablations (Replacing the Withdrawn `S4b` vs. `S1r` Claim)

The revision-1 claim that envelope structure and SPH hydrodynamics cause a `>5×` spread (`262.4–1,480.8 M_sun`) compared `S4b` and `S1r`, which differed simultaneously in seed mass (`1,000` vs. `100 M_sun`), cluster parameters, companion IMF (`1–150` vs. `5–150 M_sun`), radius inflation (`60×` vs. `1×`), and `rate_boost` (`1` vs. `6`). **That cross-scenario claim is withdrawn.**

Holding every nuisance variable fixed (`RG25` cluster `n_* = 1.49×10^6 pc^-3, R_h = 0.2 pc`, `M_0 = 1,000 M_sun`, `Mdot_acc = 0`, `t = 3 Myr`, `Z = 0.01 Z_sun`, `rate_boost = 1.0`, `segregated_1_150` companions, `24` replicas, seed `858011`):

| Collision law | `inflate` | $\bar{N}$ | Net-loss ev. | $\bar{M}_{\mathrm{add}}$ | $\bar{M}_{\mathrm{prompt}}$ | $\bar{M}_{\mathrm{wind}}$ | $\bar{M}_f$ [$M_\odot$] | $\overline{M_p/M_{\mathrm{add}}}$ | Prompt share |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `NormalMLT` | `1×` | 2.6 | `22.58%` | 34.0 | 91.2 | 120.5 | **822.3** | 1.661 | 0.268 |
| `NormalMLT` | `15×` | 25.8 | `15.32%` | 259.4 | 589.5 | 89.0 | **581.0** | 2.147 | 0.796 |
| `NormalMLT` | `60×` | 62.2 | `17.49%` | 547.2 | 1235.8 | 49.0 | **262.4** | 2.309 | 0.962 |
| `MLT++L.I.` | `1×` | 2.7 | `10.94%` | 34.3 | 42.9 | 127.1 | **864.3** | 0.497 | 0.147 |
| `MLT++L.I.` | `15×` | 32.8 | `9.28%` | 320.5 | 360.8 | 122.6 | **837.1** | 1.068 | 0.687 |
| `MLT++L.I.` | `60×` | 143.4 | `7.24%` | 1258.8 | 1228.2 | 136.4 | **894.2** | 0.977 | 0.893 |
| `MLT++` | `1×` | 2.7 | `0.00%` | 34.4 | 1.6 | 131.1 | **901.7** | 0.035 | 0.012 |
| `MLT++` | `15×` | 42.7 | `0.00%` | 413.2 | 5.9 | 179.4 | **1228.0** | 0.019 | 0.033 |
| `MLT++` | `60×` | 335.5 | `0.00%` | 2900.6 | 6.2 | 673.6 | **3220.8** | 0.002 | 0.009 |
| `Rantala26 (C=0.3)` | `1×` | 2.7 | `0.00%` | 34.4 | 9.8 | 130.1 | **894.6** | 0.293 | 0.063 |
| `Rantala26 (C=0.3)` | `60×` | 270.6 | `0.00%` | 2382.1 | 694.3 | 405.8 | **2281.9** | 0.292 | 0.631 |
| `GP26_SPH` (extrap.\*) | `1×` | 2.6 | `1.61%` | 29.2 | 4.5 | 131.6 | **893.1** | 0.159 | 0.030 |
| `GP26_SPH` (extrap.\*) | `60×` | 311.8 | `0.84%` | 2702.3 | 328.6 | 567.2 | **2806.4** | 0.122 | 0.368 |

\*Extrapolated beyond `collAIder`'s `0.2–64 M_sun` MS SPH training grid (`arXiv:2602.10191`, Sec. 2.1).

**What the controlled ablations actually show:**
- **At fixed compact radius (`inflate = 1×`):** changing only the mass-loss prescription yields only a **`1.10×` spread** (`822.3–901.7 M_sun`) and prompt share `0.012–0.268` because only `~2.6–2.7` collisions occur.
- **At fixed inflated radius (`inflate = 60×`, capped at `2,400 R_sun`):** changing only the mass-loss grid drives a **`12.3×` spread** across the three RG25 convection grids (`262.4 → 894.2 → 3,220.8 M_sun`, prompt share `0.962 → 0.893 → 0.009`), and `10.7×` between `NormalMLT` and extrapolated `GP26_SPH` (`262.4` vs. `2,806.4 M_sun`).
- **Separating radius inflation at fixed grid:** raising `inflate` from `1× → 60×` **erodes** `NormalMLT` by `3.1×` (`822.3 → 262.4 M_sun`), leaves `MLT++L.I.` nearly flat (`864.3 → 894.2 M_sun`, `p/add ≈ 1`), and **grows** `MLT++` by `3.6×` (`901.7 → 3,220.8 M_sun`). The large spread requires **both** a high collision rate (via radius inflation) **and** the divergent net-loss vs. conservative collision grid.

---

## 5. Corrected Comparison with Ramírez-Galeano et al. (2025) and Rantala et al. (2026)

### 5.1 `S5c` With Collisions OFF vs. ON (Withdrawing `"closely matching"` and `"exact RG25"`)

| Run (`M_0 = 1,000 M_sun`, `Mdot_acc = 10^-2 M_sun/yr`, `5 Myr`, `Z = 0.01 Z_sun`) | $\bar{N}$ | $\bar{M}_{\mathrm{add}}$ | $\bar{M}_{\mathrm{acc}}$ | $\bar{M}_{\mathrm{prompt}}$ | $\bar{M}_{\mathrm{wind}}$ | $\bar{M}_{\mathrm{unbound}}$ | $\bar{M}_f$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`S5c` collisions OFF** (pure RK2 accretion + Vink wind) | `0.0` | `0.0` | `50,000.0` | `0.0` | `38,416.2` | `38,416.2` | **`12,583.8`** |
| **`S5c` collisions ON** (`MLT++L.I.`, `inflate = 15×`) | `2,693.2` | `1,734.3` | `50,000.0` | `3.5` | `39,887.5` | `39,891.0` | **`12,843.2`** |
| Difference (`ON − OFF`) | `+2,693.2` | `+1,734.3` | `0.0` | `+3.5` | `+1,471.3` | `+1,474.8` (`+3.84%`) | **`+259.5`** (`+2.06%`) |

- In `S5c`, **collisions contribute only `3.35%` of total mass gain** (`1,734.3 / 51,734.3 M_sun`) and **`0.0088%` of total unbound mass** (`3.53 / 39,891.0 M_sun`). Thus the revision-1 agreement with RG25's prose numbers (`~16,000` / `~40,000 M_sun`) came from **gas accretion balanced against Vink (2018) winds**, not from reproducing RG25's conveyor-belt merger cycle.
- **Merger-supply discrepancy:** RG25 `Plot5Myr.png` (`MLT++L.I.`, `10^-2 M_sun/yr`) shows `N_col = 47,514` and a merger mass supply of `~5 × 10^4 M_sun` — **`~29×` larger** than our `S5c` (`1,734.3 M_sun`). (We also note an internal discrepancy in RG25 itself: Sec. 4.4 prose states `"approximately 4 × 10^4 M_sun"` maximum total mass lost, while `Plot5Myr.png` shows a wind-loss bar near `~8.5 × 10^4 M_sun` and Sec. 4.4 gives `2.08 × 10^-2 M_sun/yr × 5 Myr ≈ 1.04 × 10^5 M_sun`.)
- **`NormalMLT` with `Mdot_acc = 10^-4 M_sun/yr`:** RG25 reports reaching `20,000 M_sun` in `67.8 kyr` (`N_col = 20,312`, `~3.0 × 10^5 Myr^-1`). Our code with `inflate = 60×` (capped at `2,400 R_sun`) reaches only **`1,006.0 M_sun`** at `68 kyr` (`N = 3.7`) and **`1,030.6 M_sun`** at `0.5 Myr` (`N = 24.6`).

### 5.2 Unresolved `~153–213×` Collision-Rate Discrepancy vs. RG25 `Plot5Myr.png`

Evaluating the exact Heggie (1976) / Binney & Tremaine formula on RG25's stated cluster parameters (`N* = 10^5`, `M_cl = 10^5 M_sun`, `R_h = 0.2 pc`, `n_h = 0.5 N* / (4/3 pi R_h^3) = 1.49 × 10^6 pc^-3`, `<v_m^2> = 1.8 × 3GM_cl/(8R_h) = (38.1 km/s)^2`) at representative `(M, R)` read from RG25 Fig. 1(b) yields rates **`~153–213×` below** `N_col / t_end` in RG25 `Plot5Myr.png` across all three convection prescriptions:

| RG25 `Plot5Myr.png` panel | Approx. `(M, R)` [Fig. 1b] | `N_col / t_end` [Myr⁻¹] | Standard Heggie (1976) [Myr⁻¹] | Ratio `RG25 / Heggie` |
|---|---:|---:|---:|---:|
| `MLT`, `Mdot_acc = 1.0` | `(10,000 M_sun, 20,000 R_sun)` | `8,917 / 0.0103 = 865,728` | `4,811.1` | **`179.9×`** |
| `MLT++L.I.`, `Mdot_acc = 10^-4` | `(8,000 M_sun, 120 R_sun)` | `24,298 / 5.0 = 4,860` | `22.9` | **`212.6×`** |
| `MLT++L.I.`, `Mdot_acc = 10^-2` | `(16,000 M_sun, 150 R_sun)` | `47,514 / 5.0 = 9,503` | `57.2` | **`166.3×`** |
| `MLT++`, `Mdot_acc = 10^-4` | `(2,000 M_sun, 50 R_sun)` | `2,215 / 5.0 = 443` | `2.4` | **`186.0×`** |
| `MLT++`, `Mdot_acc = 10^-2` | `(16,000 M_sun, 130 R_sun)` | `37,889 / 5.0 = 7,578` | `49.5` | **`153.0×`** |

Without access to RG25's Monte Carlo implementation, we leave this nearly constant `~153–213×` offset as an **unresolved discrepancy** (and note that even using RG25's actual `NormalMLT` radius track `8,000–28,000 R_sun` would raise our rate by only `~3–12×`, not `~180×`).

### 5.3 Comparison with Rantala et al. (2026) and Legacy Law Bias

- On identical `rate_boost = 6.0` cluster settings (`S0r` vs. `S1r`), the legacy law `f = 0.1 + s + 0.4 b²` overpredicts `M_prompt / M_add` by `3.3×` (`0.373` vs. `0.113`, subject to `GP26` extrapolation above `64 M_sun`), reverses the impact-parameter sign (`+0.40` vs. `−0.2135`), and excludes net mass loss by construction.
- `S2r` (`0.270 = 282.0/1042.9`) and `S3r` (`0.279 = 459.5/1648.9`) match Rantala+2026's cumulative `m_coll / m_gain` (`HD9Z1`: `0.281`, `HD9Z2`: `0.284`) primarily because the same `C = 0.30` Glebbeek law is used, while absolute final masses (`835 / 947 M_sun` vs. `5,988 / 2,302 M_sun`) and prompt shares (`93.3% / 73.2%` vs. `42.6% / 31.3%`) differ because `S2r–S3c` use the ad-hoc `rate_boost = 6.0` single-star PDMP rather than full $N$-body hierarchical assembly.

---

## 6. Legacy Synthetic Archive (`data/`, Retained Unchanged)

All 6 compressed artifacts and `2,048` replicas in `data/` remain intact and verified by `verify.py` (`global_max_mass_balance_rel = 2.600108e-06`, `max_zero_event_wind_err = 8.026824e-05 M_sun`, **12/12** fail-closed tamper tests rejected).

---

## 7. Verified References

1. M. Volonteri, M. Habouzit, and M. Colpi, *Nature Reviews Physics* **3**, 732–743 (2021), [arXiv:2110.10175](https://arxiv.org/abs/2110.10175).
2. A. Rantala et al., *FROST-CLUSTERS – III. Metallicity-dependent intermediate mass black hole formation by runaway collisions in dense star clusters*, MNRAS (2026), [arXiv:2601.07917](https://arxiv.org/abs/2601.07917).
3. L. Ramírez-Galeano et al., *Collision-induced mass loss and mass gain on an extremely massive star*, A&A (2025), [arXiv:2506.12132](https://arxiv.org/abs/2506.12132).
4. E. González Prieto et al., *Machine Learning Methods for Stellar Collisions. I. Predicting Outcomes of SPH Simulations*, ApJ **1005**, 131 (2026), [arXiv:2602.10191](https://arxiv.org/abs/2602.10191), [doi:10.3847/1538-4357/ae6585](https://doi.org/10.3847/1538-4357/ae6585).
5. C. E. Williams et al., ApJ (2026), [arXiv:2603.26872](https://arxiv.org/abs/2603.26872).
