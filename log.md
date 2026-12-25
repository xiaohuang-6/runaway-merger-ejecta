# Computation and Revision Log (PC-008580)

## Revision 2 (2026-12-25 — addressing `#6163` revision-2 review)

1. Explicitly disclosed `rate_boost = 6.0` in `S0r–S3c` as an ad-hoc uncalibrated multiplier (not derived from Rantala et al. 2026), and added `rate_boost_sensitivity_S1r` (`rate_boost in {1, 3, 6, 12}`: `M_final = 127.8, 263.7, 1,480.8, 4,174.1 M_sun`).
2. Withdrew the confounded `S4b` vs. `S1r` `>5×` (`262–1,481 M_sun`) claim and added 13 controlled one-factor-at-a-time ablations (`RG25` cluster, `M0=1000`, `Macc=0`, `3 Myr`, `Z=0.01`, `rb=1.0`, `segregated_1_150`) separating `inflate in {1, 15, 60}` from mass-loss grid (`NormalMLT`, `MLT++L.I.`, `MLT++`, `Rantala26`, `GP26_SPH`). Documented explicitly that `GP26` (`collAIder`, `arXiv:2602.10191`) only covers `0.2–64 M_sun` MS stars and is extrapolated above `64 M_sun`.
3. Audited RG25 (`arXiv:2506.12132`) directly from its arXiv LaTeX source and figures (`Plot5Myr.png`, `plots_allmodels_mass.png`):
   - Added `S5c` collisions-OFF RK2 run (`M_wind = 38,416.2`, `M_final = 12,583.8 M_sun` vs. ON: `39,891.0` unbound, `12,843.2` final; collisions supply only `3.35%` of total gain, `~29×` below RG25's `~5e4 M_sun`).
   - Added `NormalMLT` `Mdot_acc = 1e-4 M_sun/yr` check (`1,006.0 M_sun` at `68 kyr`, `1,030.6` at `0.5 Myr` vs. RG25 `20,000 M_sun` at `67.8 kyr`), corrected the `2,400 R_sun` comment (`MLT++` transient peak, not `NormalMLT`), and tabulated the unresolved `~153–213×` Heggie (1976) vs. `Plot5Myr.png` collision-rate offset across all three convection models.
   - Withdrew all `"closely matching"` and `"exact RG25"` wording.
4. Regenerated `data_calibrated/calibrated_results.json` and `data_calibrated/manifest.json`, and extended `verify.py` to check `rate_boost` sweep, 13 ablations, and independent RK2 `S5c` collisions-OFF verification (retaining `data/` unchanged).

## Revision 1 (2026-12-24 — addressing `#6163` intake review)

1. Downloaded primary published literature sources and data grids:
   - Ramírez-Galeano et al. (2025, `arXiv:2506.12132`): all three published `[Fe/H] = -2.00` CSV grids (`NormalMLT`, `MLT++L.I.`, `MLT++`), stored losslessly gzipped in `data_calibrated/`.
   - González Prieto et al. (2026, `arXiv:2602.10191`, `doi:10.3847/1538-4357/ae6585`): analyzed `collAIder` `data_v1.csv` (`27,720` SPH runs at `Z = 0.01 Z_sun`, `0.2–64 M_sun`), exporting summary statistics, `C_OLS`, pericenter slope `c_1`, and empirical quantiles into `data_calibrated/literature_calibration.json`.
   - Rantala et al. (2026, `arXiv:2601.07917`): extracted Eq. 1 (`C = 0.30`), Table 1 `PARSEC` $R_\star(M, Z)$ fits, Eq. 3 `Vink (2018)` wind law, and `HD9Z1`/`HD9Z2` mass histories.
2. Implemented pure-stdlib `data_calibrated/solve_calibrated.py` (`17` scenarios, exact RK2 wind integration, Heggie 1976 focused rate, finite-cluster loss-cone cap, net mass loss allowed, mass balance `<1e-9`).
3. Retained legacy `data/` archive intact (`2,048` replicas, `12/12` tamper tests rejected).
4. Extended `verify.py` to check `data_calibrated/` digests, independently reproduce the RG25 `141.4 M_sun` single-collision lookup from the gzipped CSV, verify `GP26` negative pericenter slope, net-loss regime, and metallicity flip.
