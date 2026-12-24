# PC-008580: Literature-Calibrated Runaway Merger Ejecta and Pre-Collapse Bound Mass

**Problem:** `PC-008580` (*Collision ejecta and the final mass of runaway merger stars in metal-poor clusters*)  
**Status:** Partially resolved — replaces the ad-hoc `f = 0.1 + s + 0.4 b²` law, frozen collision rate, and frozen wind with published `Ramírez-Galeano et al. (2025)` `[Fe/H]=-2.00` grids (including net mass loss), `González Prieto et al. (2026)` `collAIder` SPH calibration (`27,720` runs, `Z = 0.01 Z_sun`), `Rantala et al. (2026)` Glebbeek `C=0.3` + `PARSEC` $R_\star(M,Z)$, `Vink (2018)` winds, and `Heggie (1976)` gravitational focusing; retains the legacy 2,048-replica archive in `data/` unchanged.

## Key Verified Results

- **Published benchmarks reproduced:** RG25 Sec. 3.1 `30 M_sun + 1008.7 M_sun` (`NormalMLT`): **`141.404 M_sun`** (paper: `141.4`); Rantala+2026 Appendix A doubling loss (`C=0.30`): **`0.2135`** (paper: `0.214`); GP26 `collAIder` (`v_inf = 100 km/s`): `C_OLS = 0.1406`, **`c_1 = −0.2135`** (head-on loses `2.7×` more than grazing — opposite sign of the legacy law!).
- **Legacy ad-hoc bias (`Runaway, Z = 0.01 Z_sun`):** `S0r` overpredicts `M_prompt/M_add` by `3.3×` vs. `S1r` (`0.373` vs. `0.113`) and underpredicts final bound mass by `2.55×` (`581.6` vs. `1,480.8 M_sun`).
- **Net mass loss realized (`S4b_RG25_NormalMLT_Macc0_R60x_seg`):** `17.49%` of collisions cause net mass loss, `M_prompt / M_add = 2.309` (`96.2%` prompt share), eroding a `1,000 M_sun` star down to **`262.4 M_sun`**.
- **Conveyor-belt & metallicity split:** `S5c_RG25_MLTppLI_Macc1e-2_R15x` yields `M_f = 12,843 M_sun` and `M_unbound = 39,891 M_sun` (vs. RG25 `~16,000` / `~40,000 M_sun`); `S2r`/`S3r` match Rantala+2026 `m_coll/m_gain` (`0.270/0.279` vs. `0.281/0.284`) and flip prompt share from `93.3%` (`0.01 Z_sun`) to `73.2%` (`0.10 Z_sun`) to `38.0%` (`1.00 Z_sun`).

## Verification

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```
Pure Python 3 stdlib, zero external dependencies; checks both `data/` (`12/12` tamper tests) and `data_calibrated/` (`17` scenarios, lossless published RG25 grids).
