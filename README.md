# PC-008580: Literature-Calibrated Runaway Merger Ejecta and Pre-Collapse Bound Mass

**Problem:** `PC-008580` (*Collision ejecta and the final mass of runaway merger stars in metal-poor clusters*)  
**Status:** Partially resolved — replaces the ad-hoc `f = 0.1 + s + 0.4 b²` law, frozen collision rate, and frozen wind with published `Ramírez-Galeano et al. (2025)` `[Fe/H]=-2.00` grids (allowing net mass loss), `González Prieto et al. (2026)` `collAIder` SPH calibration (`27,720` runs, `0.2–64 M_sun`, extrapolated above `64 M_sun`), `Rantala et al. (2026)` Glebbeek `C=0.3` + `PARSEC` $R_\star(M,Z)$, `Vink (2018)` winds, and `Heggie (1976)` gravitational focusing; retains the legacy 2,048-replica archive in `data/` unchanged.

## Key Verified Results (Revision 2)

- **Single-point / analytic checks:** RG25 Sec. 3.1 single-collision lookup (`30 + 1008.7 M_sun`, `NormalMLT`): **`141.404 M_sun`** (paper: `141.4`); Rantala+2026 Appendix A doubling loss (`C=0.30`): **`0.2135`** (paper: `0.214`); GP26 `collAIder` (`v_inf = 100 km/s`, `0.2–64 M_sun`): `C_OLS = 0.1406`, `c_1 = −0.2135` (opposite sign of the legacy law).
- **Ad-hoc `rate_boost = 6.0` disclosure (`S0r–S3c`):** Scenarios `S0r–S3c` apply an **ad-hoc, uncalibrated multiplier `rate_boost = 6.0`** on the Heggie (1976) rate (chosen solely to move `N` from `~2` to `~50–106`, not derived from Rantala+2026). For `S1r`, varying `rate_boost ∈ {1, 3, 6, 12}` drives `M_final` from **`127.8 → 263.7 → 1,480.8 → 4,174.1 M_sun`** (`N: 1.9 → 10.3 → 81.2 → 287.5`).
- **One-factor-at-a-time ablations (replacing the withdrawn `S4b` vs. `S1r` `>5×` claim):** Holding cluster, seed mass (`1,000 M_sun`), `Mdot_acc = 0`, `t = 3 Myr`, `Z = 0.01 Z_sun`, `rate_boost = 1.0`, and `segregated_1_150` companions fixed:
  - At compact radius (`inflate = 1×`), changing only the mass-loss grid spans **`822.3–901.7 M_sun`** (`1.10×`, `N ≈ 2.6–2.7`).
  - At inflated radius (`inflate = 60×`, capped at `2,400 R_sun`), changing only the mass-loss grid spans **`262.4` (`NormalMLT`) to `3,220.8 M_sun` (`MLT++`)** (`12.3×`, prompt share `0.962 → 0.009`), with `GP26_SPH*` (`2,806.4 M_sun`) **extrapolated beyond its `64 M_sun` SPH grid limit**.
- **Correction of RG25 comparison (`S5c` collisions OFF vs. ON):** All `"closely matching"` and `"exact RG25"` wording is **withdrawn**. With collisions switched **OFF**, `S5c` (`Mdot_acc = 10^-2 M_sun/yr`, `5 Myr`) gives `M_wind = 38,416.2 M_sun` and `M_final = 12,583.8 M_sun` — virtually identical to collisions **ON** (`M_unbound = 39,891.0`, `M_final = 12,843.2 M_sun`; collisions supply only `1,734.3 M_sun = 3.35%` of total mass gain, **`~29×` below** RG25 `Plot5Myr.png`'s `~5 × 10^4 M_sun` merger supply, and `3.5 M_sun = 0.009%` of unbound mass). For `NormalMLT` with `Mdot_acc = 10^-4 M_sun/yr`, our code stays near `1,006.0 M_sun` (`68 kyr`) / `1,030.6 M_sun` (`0.5 Myr`), whereas RG25 reports `20,000 M_sun` in `67.8 kyr`; standard Heggie (1976) evaluated on RG25's stated cluster parameters and Fig. 1(b) radii is **`~153–213×` below** RG25 `Plot5Myr.png`'s collision counts across all three convection prescriptions.

## Verification

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```
Pure Python 3 stdlib, zero external dependencies; checks both `data/` (`12/12` tamper tests) and `data_calibrated/` (`17` scenarios, `rate_boost` sweep, `13` one-factor ablations, `S5c` collisions-OFF RK2 check, and lossless published RG25 grids).
