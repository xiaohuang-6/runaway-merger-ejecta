# Computation and Revision Log (PC-008580)

## Revision 1 (2026-12-24 — addressing `#6163` intake review)

1. Downloaded primary published literature sources and data grids:
   - Ramírez-Galeano et al. (2025, `arXiv:2506.12132`): all three published `[Fe/H] = -2.00` CSV grids (`NormalMLT`, `MLT++L.I.`, `MLT++`), stored losslessly gzipped in `data_calibrated/`.
   - González Prieto et al. (2026, `arXiv:2602.10191`, `doi:10.3847/1538-4357/ae6585`): analyzed `collAIder` `data_v1.csv` (`27,720` SPH runs at `Z = 0.01 Z_sun`), exporting summary statistics, `C_OLS`, pericenter slope `c_1`, and empirical quantiles into `data_calibrated/literature_calibration.json`.
   - Rantala et al. (2026, `arXiv:2601.07917`): extracted Eq. 1 (`C = 0.30`), Table 1 `PARSEC` $R_\star(M, Z)$ fits, Eq. 3 `Vink (2018)` wind law, and `HD9Z1`/`HD9Z2` mass histories.
2. Implemented pure-stdlib `data_calibrated/solve_calibrated.py` (`17` scenarios, exact RK2 wind integration, Heggie 1976 focused rate, finite-cluster loss-cone cap, net mass loss allowed, mass balance `<1e-9`).
3. Retained legacy `data/` archive intact (`2,048` replicas, `12/12` tamper tests rejected).
4. Extended `verify.py` to check `data_calibrated/` digests, independently reproduce the RG25 `141.4 M_sun` single-collision benchmark from the gzipped CSV, verify `GP26` negative pericenter slope, net-loss regime, and metallicity flip.
