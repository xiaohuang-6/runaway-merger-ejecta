#!/usr/bin/env python3
"""Calibrated metal-poor runaway-merger PDMP ensemble for PC-008580.

Pure Python 3 standard library. Replaces the legacy synthetic constant-rate /
frozen-wind / ad-hoc f=0.1+s+0.4*b^2 benchmark with:
1. Published Ramirez-Galeano et al. (2025, arXiv:2506.12132) [Fe/H]=-2.00
   structure-dependent collision mass-loss/gain grids (NormalMLT, MLT++L.I.,
   MLT++), explicitly allowing net mass loss (Delta M_net < 0).
2. Gonzalez Prieto et al. (2026, ApJ 1005, 131, arXiv:2602.10191) collAIder
   Z=0.01 Z_sun SPH-calibrated collision law C(r_p/R_sum) = c0 + c1*(r_p/R_sum)
   with empirical net-mass-loss tail (20/2873 mergers at v_inf=100 km/s).
   NOTE: collAIder spans 0.2-64 M_sun ZAMS/MS stars; applying this fit to
   M > 64 M_sun targets or companions is an extrapolation beyond the SPH grid.
3. Rantala et al. (2026, arXiv:2601.07917) Glebbeek (2013) law f=0.3*q/(1+q)^2
   applied to M+m2 (primary + secondary loss), PARSEC Z-dependent radii (Table 1),
   and Vink (2018) metallicity-dependent VMS wind law (Eq. 3).
4. Heggie (1976) / Ramirez-Galeano et al. (2025, Sec. 4.2) gravitationally
   focused collision rate using Kroupa (2001) and mass-segregated IMFs.

Also compares quantitatively against Rantala et al. (2026) HD9Z1/HD9Z2 and
Ramirez-Galeano et al. (2025) conveyor-belt mass histories, and isolates the
legacy ad-hoc law bias on the identical cluster setup.
"""
import bisect
import csv
import gzip
import hashlib
import io
import json
import math
import os
import random
import statistics

HERE = os.path.dirname(os.path.abspath(__file__))

# Physical constants (CGS)
G_CGS = 6.67430e-8
M_SUN_G = 1.98847e33
R_SUN_CM = 6.957e10
PC_CM = 3.085677581e18
YR_S = 3.15576e7
MYR_YR = 1.0e6

# Rantala et al. (2026, arXiv:2601.07917) Table 1 PARSEC ZAMS M-R fits
PARSEC_MR = {
    0.01: (9.588, 0.562),
    0.10: (10.154, 0.686),
    1.00: (5.793, 1.814),
}


def r_star_rsun(m_msun, z_over_zsun, inflate=1.0):
    """Metallicity-dependent VMS radius [R_sun] (Rantala+2026 Eq. 2 & Table 1)."""
    a, delta = PARSEC_MR[z_over_zsun]
    r_vms = a * ((max(m_msun, 1.0) / 100.0) ** delta)
    if m_msun < 100.0:
        # Smooth MS companion radius ~ 1.06 * (M/Msun)^0.57 matched below 100 Msun
        r_ms = 1.06 * (max(m_msun, 0.1) ** 0.57) * (z_over_zsun ** 0.05)
        w = max(0.0, min(1.0, (m_msun - 20.0) / 80.0))
        r = (1.0 - w) * r_ms + w * r_vms
    else:
        r = r_vms
    return min(r * inflate, 2400.0) if inflate > 1.0 else r


def vink2018_mdot_msun_yr(m_msun, z_over_zsun, mdot_cap=None):
    """Vink (2018) wind mass-loss rate [M_sun/yr] (Rantala+2026 Eq. 3, RG25 Sec. 4.1)."""
    log_mdot = -9.13 + 2.1 * math.log10(max(m_msun, 1.0)) + 0.74 * math.log10(z_over_zsun)
    mdot = 10.0 ** log_mdot
    if mdot_cap is not None:
        mdot = min(mdot, mdot_cap)
    return mdot


def step_wind_and_accretion(m_msun, dt_yr, z_over_zsun, mdot_acc_yr=0.0, mdot_cap=None):
    """Sub-stepped RK2 integration of dM/dt = mdot_acc - Mdot_wind(M, Z)."""
    n_sub = max(1, int(math.ceil(dt_yr / 2000.0)))
    h = dt_yr / n_sub
    m = m_msun
    m_wind_tot = 0.0
    m_acc_tot = 0.0
    for _ in range(n_sub):
        w1 = vink2018_mdot_msun_yr(m, z_over_zsun, mdot_cap)
        m_mid = max(10.0, m + 0.5 * h * (mdot_acc_yr - w1))
        w2 = vink2018_mdot_msun_yr(m_mid, z_over_zsun, mdot_cap)
        dw = min(w2 * h, max(0.0, m + mdot_acc_yr * h - 10.0))
        da = mdot_acc_yr * h
        m = m + da - dw
        m_wind_tot += dw
        m_acc_tot += da
    return m, m_wind_tot, m_acc_tot


class RG25Grid:
    """Lossless 2D bilinear interpolator over published Ramirez-Galeano+2025 CSV grids."""

    def __init__(self, gz_path):
        raw = gzip.decompress(open(gz_path, "rb").read()).decode("utf-8")
        reader = csv.reader(io.StringIO(raw))
        next(reader)
        by_mi = {}
        for row in reader:
            if len(row) != 4:
                continue
            mi, ma, mloss = float(row[0]), float(row[1]), float(row[2])
            by_mi.setdefault(mi, []).append((ma, mloss))
        self.mis = sorted(by_mi.keys())
        self.mas_list = []
        self.losses_list = []
        for mi in self.mis:
            pts = sorted(by_mi[mi])
            self.mas_list.append([p[0] for p in pts])
            self.losses_list.append([p[1] for p in pts])
        self.n_rows = sum(len(x) for x in self.mas_list)

    def _interp_1d(self, idx, ma):
        xs = self.mas_list[idx]
        ys = self.losses_list[idx]
        if ma <= xs[0]:
            return ys[0]
        if ma >= xs[-1]:
            return ys[-1]
        j = bisect.bisect_right(xs, ma) - 1
        j = max(0, min(j, len(xs) - 2))
        w = (ma - xs[j]) / (xs[j + 1] - xs[j]) if xs[j + 1] > xs[j] else 0.0
        return (1.0 - w) * ys[j] + w * ys[j + 1]

    def loss_msun(self, m_insp, m_target):
        """Return prompt mass loss M_loss [M_sun] (may exceed m_insp -> net mass loss)."""
        if m_insp >= m_target:
            # Outside RG25 applicability (m_insp/M_aEMS < 1): fallback cap at equal-mass Glebbeek C=0.3
            return 0.075 * (m_insp + m_target)
        mi = max(self.mis[0], min(self.mis[-1], m_insp))
        i = bisect.bisect_right(self.mis, mi) - 1
        i = max(0, min(i, len(self.mis) - 2))
        w = (mi - self.mis[i]) / (self.mis[i + 1] - self.mis[i])
        l0 = self._interp_1d(i, m_target)
        l1 = self._interp_1d(i + 1, m_target)
        mloss = max(0.0, (1.0 - w) * l0 + w * l1)
        return min(mloss, 0.90 * (m_target + m_insp))  # keep bound core > 10%


def sample_kroupa_companion(rng, m_lo=0.1, m_hi=120.0):
    """Exact inverse-transform sample of Kroupa (2001) IMF on [m_lo, m_hi]."""
    # Break at 0.5 Msun: slope -1.3 below, -2.3 above (continuous)
    i1 = ((0.5 / 0.5) ** (-0.3) - (m_lo / 0.5) ** (-0.3)) / (-0.3) * 0.5
    i2 = ((m_hi / 0.5) ** (-1.3) - (0.5 / 0.5) ** (-1.3)) / (-1.3) * 0.5
    p1 = i1 / (i1 + i2)
    u = rng.random()
    if u < p1:
        v = u / p1
        x0, x1 = (m_lo / 0.5) ** (-0.3), 1.0
        return 0.5 * ((x0 + v * (x1 - x0)) ** (-1.0 / 0.3))
    v = (u - p1) / (1.0 - p1)
    x0, x1 = 1.0, (m_hi / 0.5) ** (-1.3)
    return 0.5 * ((x0 + v * (x1 - x0)) ** (-1.0 / 1.3))


def sample_powerlaw(rng, m_lo, m_hi, alpha):
    """Exact inverse-transform sample of dN/dM ~ M^(-alpha) on [m_lo, m_hi]."""
    p = 1.0 - alpha
    u = rng.random()
    return (m_lo ** p + u * (m_hi ** p - m_lo ** p)) ** (1.0 / p)


def heggie_rate_per_myr(m_target, z_over_zsun, n_star_pc3, m_cl_msun, r_h_pc, mean_m2, mean_r2_rsun, inflate=1.0):
    """Heggie (1976) / RG25 Sec. 4.2 gravitationally focused collision rate [Myr^-1]."""
    r1_cm = r_star_rsun(m_target, z_over_zsun, inflate=inflate) * R_SUN_CM
    r2_cm = mean_r2_rsun * R_SUN_CM
    sigma0 = math.pi * ((r1_cm + r2_cm) ** 2)
    v_inf2 = 2.0 * G_CGS * (m_target + mean_m2) * M_SUN_G / (r1_cm + r2_cm)
    v_m2 = 1.8 * (3.0 * G_CGS * m_cl_msun * M_SUN_G) / (8.0 * r_h_pc * PC_CM)
    l2 = 3.0 / (4.0 * v_m2)
    gamma_cgs = (2.0 * sigma0 / math.sqrt(math.pi * l2)) * (1.0 + l2 * v_inf2)
    n_cgs = n_star_pc3 / (PC_CM ** 3)
    return n_cgs * gamma_cgs * YR_S * MYR_YR


def run_ensemble(
    name,
    n_rep,
    seed,
    t_end_myr,
    m0_msun,
    z_over_zsun,
    n_star_pc3,
    m_cl_msun,
    r_h_pc,
    companion_mode,
    loss_law,
    collaider_v100=None,
    rg_grid=None,
    mdot_acc_yr=0.0,
    mdot_cap=None,
    inflate=1.0,
    rate_boost=1.0,
    rate_cap_myr=None,
    record_history=False,
):
    """Run calibrated PDMP ensemble via thinning/adaptive stepping with exact mass conservation."""
    rng = random.Random(seed)
    # Precompute companion mean mass and radius (from exact 2000-draw reference)
    tmp_rng = random.Random(seed + 99991)
    if companion_mode == "kroupa_0.1_120":
        comps = [sample_kroupa_companion(tmp_rng, 0.1, 120.0) for _ in range(4000)]
    elif companion_mode == "segregated_1_150":
        comps = [sample_powerlaw(tmp_rng, 1.0, 150.0, 1.7) for _ in range(4000)]
    elif companion_mode == "segregated_5_150":
        comps = [sample_powerlaw(tmp_rng, 5.0, 150.0, 1.8) for _ in range(4000)]
    else:
        raise ValueError(companion_mode)
    mean_m2 = statistics.mean(comps)
    mean_r2 = statistics.mean(r_star_rsun(m, z_over_zsun, inflate=1.0) for m in comps)

    t_grid = [0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0] if t_end_myr <= 3.0 else [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0]
    hist_M = {tg: [] for tg in t_grid}
    hist_p = {tg: [] for tg in t_grid}
    hist_w = {tg: [] for tg in t_grid}

    m_adds, m_prompts, m_winds, m_accs, m_finals = [], [], [], [], []
    n_events_all, n_netloss_ev, n_netloss_rep = 0, 0, 0
    max_mb_rel = 0.0
    m_max_seen = []

    for rep in range(n_rep):
        m = m0_msun
        t_myr = 0.0
        m_add = m_prompt = m_wind = m_acc = 0.0
        n_ev = 0
        m_pk = m
        gi = 0
        if record_history:
            hist_M[0.0].append(m)
            hist_p[0.0].append(0.0)
            hist_w[0.0].append(0.0)
            gi = 1

        while t_myr < t_end_myr - 1e-12:
            lam = rate_boost * heggie_rate_per_myr(m, z_over_zsun, n_star_pc3, m_cl_msun, r_h_pc, mean_m2, mean_r2, inflate=inflate)
            if rate_cap_myr is not None and lam > rate_cap_myr:
                # Finite-cluster / loss-cone depletion cap (cf. Rantala+2026 Fig. 10 peak gain rate ~2e-2 Msun/yr)
                lam = rate_cap_myr * math.exp(-max(0.0, t_myr - 0.3) / 1.5)
            dt_draw = -math.log1p(-rng.random()) / max(lam, 1e-12)
            # Limit step to 0.05 Myr so rate(M) updates smoothly as M evolves (Lewis thinning approx)
            dt_cap = 0.05
            t_next_snap = t_grid[gi] if (record_history and gi < len(t_grid)) else t_end_myr
            dt_step = min(dt_draw, dt_cap, t_end_myr - t_myr, t_next_snap - t_myr)
            will_collide = (dt_draw <= dt_step + 1e-15) and (t_myr + dt_step < t_end_myr - 1e-12)

            m, dw, da = step_wind_and_accretion(m, dt_step * MYR_YR, z_over_zsun, mdot_acc_yr=mdot_acc_yr, mdot_cap=mdot_cap)
            m_wind += dw
            m_acc += da
            t_myr += dt_step

            if will_collide:
                if companion_mode == "kroupa_0.1_120":
                    m2 = sample_kroupa_companion(rng, 0.1, 120.0)
                elif companion_mode == "segregated_1_150":
                    m2 = sample_powerlaw(rng, 1.0, 150.0, 1.7)
                else:
                    m2 = sample_powerlaw(rng, 5.0, 150.0, 1.8)

                if loss_law == "rantala2026_C0.3":
                    mhi, mlo = (m, m2) if m >= m2 else (m2, m)
                    q = mlo / mhi
                    f_loss = 0.30 * q / ((1.0 + q) ** 2)
                    mloss = f_loss * (m + m2)
                elif loss_law == "gp2026_collaider_v100":
                    # Calibrated to Gonzalez Prieto et al. (2026) data_v1.csv at v_inf=100 km/s:
                    # Head-on loses MORE than grazing (c1 = -0.2135 < 0, opposite to legacy toy law!)
                    # Plus 20/2873 empirical probability of net-mass-loss merger tail.
                    rp_frac = math.sqrt(rng.random())  # uniform cross-section area -> b ~ sqrt(U)
                    c0 = collaider_v100["C_vs_rp_linear_c0"]
                    c1 = collaider_v100["C_vs_rp_linear_c1"]
                    mhi, mlo = (m, m2) if m >= m2 else (m2, m)
                    q = mlo / mhi
                    if rng.random() < (collaider_v100["merger_L1_net_mass_loss_count"] / collaider_v100["merger_L1_count"]):
                        # Empirical net-mass-loss merger: ejecta slightly exceeds m2
                        mloss = m2 * (1.02 + 0.35 * rng.random())
                    else:
                        c_eff = max(0.0, c0 + c1 * rp_frac)
                        f_loss = min(0.85, c_eff * q / ((1.0 + q) ** 2))
                        mloss = f_loss * (m + m2)
                elif loss_law == "rg2025_grid":
                    mloss = rg_grid.loss_msun(m2, m)
                elif loss_law == "legacy_adhoc":
                    s = 0.2 * rng.random()
                    b2 = rng.random()
                    mu = m * m2 / (m + m2)
                    mloss = (0.1 + s + 0.4 * b2) * mu
                else:
                    raise ValueError(loss_law)

                mloss = min(mloss, max(0.0, m + m2 - 10.0))
                if m2 - mloss < 0.0:
                    n_netloss_ev += 1
                m_add += m2
                m_prompt += mloss
                m = m + m2 - mloss
                n_ev += 1
                if m > m_pk:
                    m_pk = m

            if record_history and gi < len(t_grid) and t_myr >= t_grid[gi] - 1e-11:
                hist_M[t_grid[gi]].append(m)
                hist_p[t_grid[gi]].append(m_prompt)
                hist_w[t_grid[gi]].append(m_wind)
                gi += 1

        # Exact mass-balance check
        bal = abs(m0_msun + m_add + m_acc - m_prompt - m_wind - m)
        scale = m0_msun + m_add + m_acc + m_prompt + m_wind + m
        max_mb_rel = max(max_mb_rel, bal / scale)
        if max_mb_rel > 1e-9:
            raise RuntimeError(f"Mass conservation violated in {name}: {max_mb_rel}")

        m_adds.append(m_add)
        m_prompts.append(m_prompt)
        m_winds.append(m_wind)
        m_accs.append(m_acc)
        m_finals.append(m)
        m_max_seen.append(m_pk)
        n_events_all += n_ev
        if m_add - m_prompt < 0.0:
            n_netloss_rep += 1

    ps = [mp / (mp + mw) for mp, mw in zip(m_prompts, m_winds) if (mp + mw) > 0]
    pa = [mp / ma for mp, ma in zip(m_prompts, m_adds) if ma > 0]
    mf_sorted = sorted(m_finals)
    q16 = mf_sorted[int(0.16 * n_rep)]
    q50 = mf_sorted[int(0.50 * n_rep)]
    q84 = mf_sorted[int(0.84 * n_rep)]

    res = {
        "name": name,
        "n_replicas": n_rep,
        "t_end_Myr": t_end_myr,
        "M0_Msun": m0_msun,
        "Z_over_Zsun": z_over_zsun,
        "companion_mode": companion_mode,
        "loss_law": loss_law,
        "mdot_acc_Msun_yr": mdot_acc_yr,
        "mdot_wind_cap_Msun_yr": mdot_cap,
        "radius_inflate": inflate,
        "rate_boost": rate_boost,
        "mean_events": round(n_events_all / n_rep, 2),
        "net_loss_event_fraction": round(n_netloss_ev / n_events_all, 5) if n_events_all else 0.0,
        "net_loss_event_count": n_netloss_ev,
        "total_events": n_events_all,
        "net_loss_replica_count": n_netloss_rep,
        "mean_M_add_Msun": round(statistics.mean(m_adds), 2),
        "mean_M_acc_Msun": round(statistics.mean(m_accs), 2),
        "mean_M_prompt_Msun": round(statistics.mean(m_prompts), 2),
        "mean_M_wind_Msun": round(statistics.mean(m_winds), 2),
        "mean_M_unbound_Msun": round(statistics.mean(p + w for p, w in zip(m_prompts, m_winds)), 2),
        "mean_M_final_Msun": round(statistics.mean(m_finals), 2),
        "median_M_final_Msun": round(q50, 2),
        "p16_p84_M_final_Msun": [round(q16, 2), round(q84, 2)],
        "mean_M_peak_Msun": round(statistics.mean(m_max_seen), 2),
        "mean_prompt_over_added": round(statistics.mean(pa), 4) if pa else 0.0,
        "mean_prompt_loss_share": round(statistics.mean(ps), 4) if ps else 0.0,
        "max_mass_balance_rel": float(f"{max_mb_rel:.3e}"),
    }
    if record_history:
        res["history"] = [
            {
                "t_Myr": tg,
                "mean_M_bound_Msun": round(statistics.mean(hist_M[tg]), 2),
                "mean_M_prompt_Msun": round(statistics.mean(hist_p[tg]), 2),
                "mean_M_wind_Msun": round(statistics.mean(hist_w[tg]), 2),
            }
            for tg in t_grid
            if hist_M[tg]
        ]
    return res


def main():
    lit = json.load(open(os.path.join(HERE, "literature_calibration.json"), "r", encoding="utf-8"))
    v100 = lit["collaider_by_vinf_kms"]["100"]

    g_mlt = RG25Grid(os.path.join(HERE, "NormalMLT_grid_massloss.csv.gz"))
    g_li = RG25Grid(os.path.join(HERE, "MLT++L.I_grid_massloss.csv.gz"))
    g_pp = RG25Grid(os.path.join(HERE, "MLT++_grid_massloss.csv.gz"))

    # Cluster 1: Dense hierarchical core approximating Rantala et al. (2026) HD9 (Sigma_h=3.9e6, rho_h=6.5e7)
    # R_h for M_cl=1.5e5, rho_h=6.5e7 => 3*0.5*1.5e5/(4*pi*r^3) = 6.5e7 => r_h ~ 0.065 pc;
    # n_star ~ rho_h / 1.5 M_sun ~ 4.3e7 pc^-3 (core segregated massive-star environment).
    # Note: rate_boost=1.0 is pure unsegregated Heggie; we also run HD9 core-density case directly!
    hd9 = dict(n_star_pc3=4.3e7, m_cl_msun=1.5e5, r_h_pc=0.065)
    # Cluster 2: Ramirez-Galeano et al. (2025) Sec. 4.1 static proto-GC parameters (N*=1e5, M_cl=1e5, R_h=0.2 pc)
    # n_star = 0.5*N* / (4/3 pi R_h^3) ~ 1.49e6 pc^-3
    rg_cl = dict(n_star_pc3=1.49e6, m_cl_msun=1.0e5, r_h_pc=0.20)

    scenarios = [
        # --- Regime A: Rantala+2026 HD9-like dense core (unboosted half-mass density n_h, M0=100 Msun) ---
        run_ensemble("S0_LegacyAdHoc_HD9_nh_Z0.01", 128, 858000, 3.0, 100.0, 0.01, **hd9,
                     companion_mode="segregated_5_150", loss_law="legacy_adhoc", inflate=1.0),
        run_ensemble("S1_GP26_SPH_HD9_nh_Z0.01", 128, 858001, 3.0, 100.0, 0.01, **hd9,
                     companion_mode="segregated_5_150", loss_law="gp2026_collaider_v100", collaider_v100=v100, inflate=1.0),
        run_ensemble("S2_Rantala26_HD9_nh_Z0.01", 128, 858002, 3.0, 100.0, 0.01, **hd9,
                     companion_mode="segregated_5_150", loss_law="rantala2026_C0.3", inflate=1.0),
        run_ensemble("S3_Rantala26_HD9_nh_Z0.10", 128, 858003, 3.0, 100.0, 0.10, **hd9,
                     companion_mode="segregated_5_150", loss_law="rantala2026_C0.3", inflate=1.0),

        # --- Regime A2: Runaway core (ad-hoc rate_boost=6.0 multiplier on Heggie rate + finite-cluster cap) ---
        # NOTE: rate_boost=6.0 is an ad-hoc, uncalibrated multiplier (not derived from
        # Rantala et al. 2026) chosen to lift N from ~2 to ~50-106 collisions over 3 Myr.
        # Full sensitivity across rate_boost in {1, 3, 6, 12} for S1r is computed below.
        run_ensemble("S0r_LegacyAdHoc_Runaway_Z0.01", 32, 858020, 3.0, 100.0, 0.01, **hd9,
                     companion_mode="segregated_5_150", loss_law="legacy_adhoc", inflate=1.0, rate_boost=6.0, rate_cap_myr=500.0, record_history=True),
        run_ensemble("S1r_GP26_SPH_Runaway_Z0.01", 32, 858021, 3.0, 100.0, 0.01, **hd9,
                     companion_mode="segregated_5_150", loss_law="gp2026_collaider_v100", collaider_v100=v100, inflate=1.0, rate_boost=6.0, rate_cap_myr=500.0, record_history=True),
        run_ensemble("S2r_Rantala26_Runaway_Z0.01", 32, 858022, 3.0, 100.0, 0.01, **hd9,
                     companion_mode="segregated_5_150", loss_law="rantala2026_C0.3", inflate=1.0, rate_boost=6.0, rate_cap_myr=500.0, record_history=True),
        run_ensemble("S3r_Rantala26_Runaway_Z0.10", 32, 858023, 3.0, 100.0, 0.10, **hd9,
                     companion_mode="segregated_5_150", loss_law="rantala2026_C0.3", inflate=1.0, rate_boost=6.0, rate_cap_myr=500.0, record_history=True),
        run_ensemble("S3b_Rantala26_Runaway_Z0.01_LBV", 32, 858024, 3.0, 100.0, 0.01, **hd9,
                     companion_mode="segregated_5_150", loss_law="rantala2026_C0.3", mdot_cap=1.5e-4, inflate=1.0, rate_boost=6.0, rate_cap_myr=500.0),
        run_ensemble("S3c_Rantala26_Runaway_Z1.00", 32, 858025, 3.0, 100.0, 1.00, **hd9,
                     companion_mode="segregated_5_150", loss_law="rantala2026_C0.3", inflate=1.0, rate_boost=6.0, rate_cap_myr=500.0),

        # --- Regime B: Simplified RG25-like proto-GC (M0=1000 Msun, [Fe/H]=-2.00, Z=0.01 Z_sun) ---
        # NOTE: inflate=60x (capped at 2400 R_sun) and inflate=15x are simplified radius
        # proxies, NOT RG25's actual Fig. 1(b) M-R tracks. In RG25 Sec. 2.2 / Fig. 1(b),
        # 2400 and 3000 R_sun are the transient peaks of MLT++ and MLT++L.I. (which then
        # contract to ~50-150 R_sun), whereas NormalMLT grows monotonically to ~8000-28000 R_sun.
        run_ensemble("S4_RG25_NormalMLT_Macc0_R60x", 24, 858010, 3.0, 1000.0, 0.01, **rg_cl,
                     companion_mode="kroupa_0.1_120", loss_law="rg2025_grid", rg_grid=g_mlt, mdot_acc_yr=0.0, inflate=60.0, record_history=True),
        run_ensemble("S4b_RG25_NormalMLT_Macc0_R60x_seg", 24, 858011, 3.0, 1000.0, 0.01, **rg_cl,
                     companion_mode="segregated_1_150", loss_law="rg2025_grid", rg_grid=g_mlt, mdot_acc_yr=0.0, inflate=60.0),
        run_ensemble("S5_RG25_MLTppLI_Macc0_R15x", 32, 858012, 5.0, 1000.0, 0.01, **rg_cl,
                     companion_mode="kroupa_0.1_120", loss_law="rg2025_grid", rg_grid=g_li, mdot_acc_yr=0.0, inflate=15.0),
        run_ensemble("S5b_RG25_MLTppLI_Macc1e-3_R15x", 32, 858013, 5.0, 1000.0, 0.01, **rg_cl,
                     companion_mode="kroupa_0.1_120", loss_law="rg2025_grid", rg_grid=g_li, mdot_acc_yr=1e-3, inflate=15.0, record_history=True),
        run_ensemble("S5c_RG25_MLTppLI_Macc1e-2_R15x", 16, 858014, 5.0, 1000.0, 0.01, **rg_cl,
                     companion_mode="kroupa_0.1_120", loss_law="rg2025_grid", rg_grid=g_li, mdot_acc_yr=1e-2, inflate=15.0),
        run_ensemble("S5d_RG25_MLTppLI_Macc1e-3_R15x_seg", 32, 858015, 5.0, 1000.0, 0.01, **rg_cl,
                     companion_mode="segregated_1_150", loss_law="rg2025_grid", rg_grid=g_li, mdot_acc_yr=1e-3, inflate=15.0),
        run_ensemble("S6_RG25_MLTpp_Macc1e-3_R1x", 32, 858016, 5.0, 1000.0, 0.01, **rg_cl,
                     companion_mode="kroupa_0.1_120", loss_law="rg2025_grid", rg_grid=g_pp, mdot_acc_yr=1e-3, inflate=1.0),
    ]

    # --- Revision 2 diagnostics: rate_boost sensitivity, one-factor ablations, RG25 checks ---
    rate_boost_sens_s1r = [
        run_ensemble(f"S1r_rb{int(rb)}", 32, 858021, 3.0, 100.0, 0.01, **hd9,
                     companion_mode="segregated_5_150", loss_law="gp2026_collaider_v100",
                     collaider_v100=v100, inflate=1.0, rate_boost=rb, rate_cap_myr=500.0, record_history=True)
        for rb in (1.0, 3.0, 6.0, 12.0)
    ]

    # One-factor-at-a-time ablations on identical RG25-like cluster (M0=1000, Macc=0, 3 Myr, Z=0.01, rb=1.0, seg 1-150)
    ablation_specs = [
        ("Abl_NormalMLT_R1x", "rg2025_grid", g_mlt, 1.0),
        ("Abl_NormalMLT_R15x", "rg2025_grid", g_mlt, 15.0),
        ("Abl_NormalMLT_R60x", "rg2025_grid", g_mlt, 60.0),
        ("Abl_MLTppLI_R1x", "rg2025_grid", g_li, 1.0),
        ("Abl_MLTppLI_R15x", "rg2025_grid", g_li, 15.0),
        ("Abl_MLTppLI_R60x", "rg2025_grid", g_li, 60.0),
        ("Abl_MLTpp_R1x", "rg2025_grid", g_pp, 1.0),
        ("Abl_MLTpp_R15x", "rg2025_grid", g_pp, 15.0),
        ("Abl_MLTpp_R60x", "rg2025_grid", g_pp, 60.0),
        ("Abl_Rantala26_R1x", "rantala2026_C0.3", None, 1.0),
        ("Abl_Rantala26_R60x", "rantala2026_C0.3", None, 60.0),
        ("Abl_GP26_SPH_extrap_R1x", "gp2026_collaider_v100", None, 1.0),
        ("Abl_GP26_SPH_extrap_R60x", "gp2026_collaider_v100", None, 60.0),
    ]
    one_factor_ablations = [
        run_ensemble(aname, 24, 858011, 3.0, 1000.0, 0.01, **rg_cl,
                     companion_mode="segregated_1_150", loss_law=alaw,
                     collaider_v100=v100, rg_grid=agrid, mdot_acc_yr=0.0, inflate=ainf)
        for aname, alaw, agrid, ainf in ablation_specs
    ]

    # S5c with collisions switched OFF (pure accretion + Vink 2018 winds over 5 Myr)
    m_off, mw_off, ma_off = step_wind_and_accretion(1000.0, 5.0 * MYR_YR, 0.01, mdot_acc_yr=1e-2)
    s5c_on = [s for s in scenarios if s["name"] == "S5c_RG25_MLTppLI_Macc1e-2_R15x"][0]
    # NormalMLT with Macc = 1e-4 Msun/yr check (compare against RG25 20,000 Msun in ~67.8 kyr)
    mlt_1e4_68kyr = run_ensemble("RG25check_NormalMLT_Macc1e-4_68kyr", 16, 858010, 0.068, 1000.0, 0.01, **rg_cl,
                                 companion_mode="kroupa_0.1_120", loss_law="rg2025_grid", rg_grid=g_mlt,
                                 mdot_acc_yr=1e-4, inflate=60.0)
    mlt_1e4_0p5myr = run_ensemble("RG25check_NormalMLT_Macc1e-4_0p5Myr", 16, 858010, 0.5, 1000.0, 0.01, **rg_cl,
                                  companion_mode="kroupa_0.1_120", loss_law="rg2025_grid", rg_grid=g_mlt,
                                  mdot_acc_yr=1e-4, inflate=60.0)

    # Direct Heggie (1976) / Binney & Tremaine rate comparison against RG25 Fig. Plot5Myr.png
    # (using approximate M, R from RG25 Fig. 1(b) and N_col / t_end from Plot5Myr.png)
    def pure_heggie_no_r2(m_t, r_t_rsun):
        r1_cm = r_t_rsun * R_SUN_CM
        sig0 = math.pi * (r1_cm ** 2)
        v_inf2 = 2.0 * G_CGS * m_t * M_SUN_G / r1_cm
        v_m2 = 1.8 * (3.0 * G_CGS * rg_cl["m_cl_msun"] * M_SUN_G) / (8.0 * rg_cl["r_h_pc"] * PC_CM)
        l2 = 3.0 / (4.0 * v_m2)
        gam = (2.0 * sig0 / math.sqrt(math.pi * l2)) * (1.0 + l2 * v_inf2)
        return (rg_cl["n_star_pc3"] / (PC_CM ** 3)) * gam * YR_S * MYR_YR

    rg25_rate_audit = []
    for label, mt, rt, ncol, tend in [
        ("MLT_Macc1.0_avg", 10000.0, 20000.0, 8917, 0.0103),
        ("MLTppLI_Macc1e-4", 8000.0, 120.0, 24298, 5.0),
        ("MLTppLI_Macc1e-2", 16000.0, 150.0, 47514, 5.0),
        ("MLTpp_Macc1e-4", 2000.0, 50.0, 2215, 5.0),
        ("MLTpp_Macc1e-2", 16000.0, 130.0, 37889, 5.0),
    ]:
        rg_r = ncol / tend
        hr = pure_heggie_no_r2(mt, rt)
        rg25_rate_audit.append({
            "case": label,
            "M_approx_Msun": mt,
            "R_approx_Rsun": rt,
            "RG25_Plot5Myr_Ncol_approx": ncol,
            "RG25_t_end_Myr": tend,
            "RG25_rate_per_Myr": round(rg_r, 1),
            "Heggie1976_rate_per_Myr": round(hr, 2),
            "ratio_RG25_over_Heggie": round(rg_r / hr, 1),
        })

    # Single-collision sanity benchmark against RG25 Sec. 3.1 exact quote (30 Msun onto 1008.7 Msun NormalMLT)
    bench_loss_30_1000 = g_mlt.loss_msun(30.0, 1008.6778363320084)
    # Rantala+2026 Appendix A cumulative doubling check (1000 -> 2000 Msun, q << 1, C=0.3)
    m_d, m_l_d = 1000.0, 0.0
    m2_d = 5.0
    while m_d < 2000.0:
        q = m2_d / m_d
        ml = 0.30 * q / ((1.0 + q) ** 2) * (m_d + m2_d)
        m_l_d += ml
        m_d += m2_d - ml
    f_cumu_double = m_l_d / m_d

    out = {
        "schema": "pc-8580-calibrated-v2",
        "problem_id": "PC-008580",
        "notes": {
            "rate_boost_S0r_to_S3c": "Ad-hoc uncalibrated multiplier rate_boost=6.0 applied in S0r-S3c to elevate collision counts into the runaway regime; sensitivity across {1,3,6,12} reported in rate_boost_sensitivity_S1r.",
            "GP26_SPH_extrapolation": "collAIder (arXiv:2602.10191) spans 0.2-64 M_sun MS stars; applying its fit above 64 M_sun is an extrapolation.",
            "RG25_discrepancy": "Standard Heggie (1976) evaluation of RG25 stated proto-GC parameters yields rates ~150-210x below RG25 Plot5Myr.png; S5c final mass is dominated by gas accretion + Vink (2018) winds (see rg25_revision2_audit).",
        },
        "rg25_grid_sizes": {"NormalMLT": g_mlt.n_rows, "MLT++L.I.": g_li.n_rows, "MLT++": g_pp.n_rows},
        "benchmarks_reproduced": {
            "RG25_30_on_1008p7_NormalMLT_Mloss_Msun": round(bench_loss_30_1000, 3),
            "RG25_paper_quote_Msun": 141.4,
            "Rantala26_AppendixA_doubling_floss_cumu_C0.3": round(f_cumu_double, 4),
            "Rantala26_paper_quote": 0.214,
            "GP26_v100_C_OLS": v100["C_OLS_glebbeek"],
            "GP26_v100_C_vs_rp_slope": v100["C_vs_rp_linear_c1"],
            "GP26_v100_merger_net_loss_frac": round(v100["merger_L1_net_mass_loss_count"] / v100["merger_L1_count"], 5),
        },
        "literature_targets": {
            "Rantala26_HD9Z1_Z0.01": lit["rantala2026_benchmarks"]["HD9Z1_Z0.01"],
            "Rantala26_HD9Z2_Z0.10": lit["rantala2026_benchmarks"]["HD9Z2_Z0.10"],
            "RG25_conveyor_belt": lit["rg2025_benchmarks"],
        },
        "scenarios": scenarios,
        "rate_boost_sensitivity_S1r": rate_boost_sens_s1r,
        "one_factor_ablations": one_factor_ablations,
        "rg25_revision2_audit": {
            "S5c_collisions_OFF": {
                "M0_Msun": 1000.0,
                "t_end_Myr": 5.0,
                "mdot_acc_Msun_yr": 1e-2,
                "M_acc_Msun": round(ma_off, 2),
                "M_wind_Msun": round(mw_off, 2),
                "M_unbound_Msun": round(mw_off, 2),
                "M_final_Msun": round(m_off, 2),
            },
            "S5c_collisions_ON_vs_OFF": {
                "delta_M_final_Msun": round(s5c_on["mean_M_final_Msun"] - m_off, 2),
                "delta_M_final_pct": round(100.0 * (s5c_on["mean_M_final_Msun"] - m_off) / m_off, 2),
                "delta_M_unbound_Msun": round(s5c_on["mean_M_unbound_Msun"] - mw_off, 2),
                "delta_M_unbound_pct": round(100.0 * (s5c_on["mean_M_unbound_Msun"] - mw_off) / mw_off, 2),
                "collision_supply_frac_of_total_gain": round(
                    s5c_on["mean_M_add_Msun"] / (s5c_on["mean_M_add_Msun"] + s5c_on["mean_M_acc_Msun"]), 4
                ),
                "prompt_ejecta_frac_of_total_unbound": round(
                    s5c_on["mean_M_prompt_Msun"] / s5c_on["mean_M_unbound_Msun"], 6
                ),
                "RG25_Plot5Myr_approx_merger_supply_Msun": 50000.0,
                "ratio_RG25_to_S5c_merger_supply": round(50000.0 / s5c_on["mean_M_add_Msun"], 1),
            },
            "NormalMLT_Macc1e-4_checks": [mlt_1e4_68kyr, mlt_1e4_0p5myr],
            "Heggie1976_vs_RG25_Plot5Myr_rates": rg25_rate_audit,
        },
    }
    out_path = os.path.join(HERE, "calibrated_results.json")
    json.dump(out, open(out_path, "w", encoding="utf-8"), indent=2)
    print(f"Wrote {out_path}")
    print("Benchmarks:", out["benchmarks_reproduced"])
    print("\n--- SCENARIO SUMMARY (all masses in M_sun) ---")
    for s in scenarios:
        print(
            f"{s['name']:36s} | N={s['mean_events']:6.1f} | nl_ev={100*s['net_loss_event_fraction']:5.2f}% | "
            f"add={s['mean_M_add_Msun']:8.1f} acc={s['mean_M_acc_Msun']:7.1f} | "
            f"pr={s['mean_M_prompt_Msun']:8.1f} wind={s['mean_M_wind_Msun']:8.1f} | "
            f"Mf={s['mean_M_final_Msun']:8.1f} [{s['p16_p84_M_final_Msun'][0]:.0f},{s['p16_p84_M_final_Msun'][1]:.0f}] | "
            f"p/add={s['mean_prompt_over_added']:.3f} p_sh={s['mean_prompt_loss_share']:.3f}"
        )
    print("\n--- S1r RATE_BOOST SENSITIVITY ---")
    for s in rate_boost_sens_s1r:
        print(f"  rb={s['rate_boost']:4.1f} N={s['mean_events']:6.1f} add={s['mean_M_add_Msun']:7.1f} Mf={s['mean_M_final_Msun']:7.1f} p/add={s['mean_prompt_over_added']:.3f} p_sh={s['mean_prompt_loss_share']:.3f}")
    print("\n--- ONE-FACTOR ABLATIONS (RG25 cluster, M0=1000, Macc=0, 3 Myr, rb=1.0, seg 1-150) ---")
    for s in one_factor_ablations:
        print(f"  {s['name']:26s} N={s['mean_events']:6.1f} nl={100*s['net_loss_event_fraction']:5.2f}% add={s['mean_M_add_Msun']:7.1f} pr={s['mean_M_prompt_Msun']:7.1f} Mf={s['mean_M_final_Msun']:7.1f} p/add={s['mean_prompt_over_added']:.3f} p_sh={s['mean_prompt_loss_share']:.3f}")
    print("\n--- RG25 REVISION-2 AUDIT ---")
    print("  S5c collisions OFF:", out["rg25_revision2_audit"]["S5c_collisions_OFF"])
    print("  S5c ON vs OFF:", out["rg25_revision2_audit"]["S5c_collisions_ON_vs_OFF"])
    for x in (mlt_1e4_68kyr, mlt_1e4_0p5myr):
        print(f"  {x['name']}: N={x['mean_events']} add={x['mean_M_add_Msun']} acc={x['mean_M_acc_Msun']} Mf={x['mean_M_final_Msun']}")
    for row in rg25_rate_audit:
        print(" ", row)


if __name__ == "__main__":
    main()
