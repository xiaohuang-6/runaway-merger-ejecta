#!/usr/bin/env python3
"""Self-contained pure-stdlib verifier for PC-008580 (calibrated + legacy archive)."""
import gzip
import hashlib
import json
import math
import pathlib
import shutil
import statistics
import sys
import tempfile


class VerificationError(RuntimeError):
    """Raised on any failed invariant, integrity, or schema check."""


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise VerificationError(msg)


def verify_manifest(data_dir):
    manifest_path = data_dir / "manifest.json"
    require(manifest_path.is_file(), "missing data/manifest.json")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    require(manifest.get("problem_id") == "PC-008580", "manifest problem_id mismatch")
    files = manifest.get("files")
    require(isinstance(files, list) and len(files) == 6, "expected 6 manifest entries")
    raw_map = {}
    for entry in files:
        gz_path = data_dir / entry["file"]
        require(gz_path.is_file(), f"missing artifact {entry['file']}")
        gz_bytes = gz_path.read_bytes()
        require(len(gz_bytes) == entry["gzip_bytes"], f"gzip byte mismatch: {entry['file']}")
        require(hashlib.sha256(gz_bytes).hexdigest() == entry["gzip_sha256"], f"gzip sha256 mismatch: {entry['file']}")
        raw_bytes = gzip.decompress(gz_bytes)
        require(len(raw_bytes) == entry["raw_bytes"], f"raw byte mismatch: {entry['file']}")
        require(hashlib.sha256(raw_bytes).hexdigest() == entry["raw_sha256"], f"raw sha256 mismatch: {entry['file']}")
        raw_map[entry["source_file"]] = raw_bytes
    return raw_map


def verify_analytics():
    for s_i in range(21):
        s = 0.01 * s_i
        for b_i in range(21):
            b = 0.05 * b_i
            f = 0.1 + s + 0.4 * b * b
            require(0.1 - 1e-15 <= f <= 0.7 + 1e-15, f"f out of [0.1, 0.7]: {f}")
            for M in (5.0, 70.0, 100.0, 300.0, 1000.0):
                for m2 in (5.0, 15.0, 45.0, 75.0):
                    net = m2 - f * (M * m2 / (M + m2))
                    require(net > 0.3 * m2 - 1e-12 and net >= 1.5 - 1e-12, f"legacy constructiveness bound failed: {net}")
    ln15 = math.log(15.0)
    e_m2 = 70.0 / ln15
    e_m2_sq = (75.0 ** 2 - 5.0 ** 2) / (2.0 * ln15)
    return {"E_m2": e_m2, "SD_m2": math.sqrt(e_m2_sq - e_m2 ** 2), "E_f": 0.4, "SD_f": math.sqrt(1.0 / 60.0)}


def verify_dataset(raw_map, theory):
    T = 3.0
    e_m2 = theory["E_m2"]
    expected_keys = {"seed", "initial", "rate", "wind_rate", "loss_offset", "events", "added", "prompt", "winds", "final"}
    total_records, global_max_mb_rel, global_max_z_err = 0, 0.0, 0.0
    shard_rows = []
    prev_pfrac = prev_mratio = -1.0

    for sh in range(4):
        fname = f"results_{sh}.json"
        obj = json.loads(raw_map[fname].decode("utf-8"))
        require(obj.get("pc") == 8580 and obj.get("shard") == sh and obj.get("target") == 512, f"{fname}: header mismatch")
        reps = obj.get("replicas")
        require(isinstance(reps, list) and len(reps) == 512, f"{fname}: expected 512 replicas")
        lam = 1 + 2 * sh
        max_mb_rel = max_z_err = 0.0
        n_zero = 0
        for idx, r in enumerate(reps):
            require(isinstance(r, dict) and set(r.keys()) == expected_keys, f"{fname}[{idx}]: bad keys")
            require(r["seed"] == 8580 * 1_000_000_000 + sh * 1_000_000 + idx, f"{fname}[{idx}]: seed mismatch")
            require(r["rate"] == lam, f"{fname}[{idx}]: rate mismatch")
            init, wr, s, ev = float(r["initial"]), float(r["wind_rate"]), float(r["loss_offset"]), r["events"]
            added, prompt, winds, final = float(r["added"]), float(r["prompt"]), float(r["winds"]), float(r["final"])
            require(isinstance(ev, int) and ev >= 0, f"{fname}[{idx}]: bad events")
            require(70.0 <= init <= 100.0 and 0.01 <= wr <= 0.06 and 0.0 <= s <= 0.2, f"{fname}[{idx}]: param out of range")
            require(added >= 0.0 and prompt >= 0.0 and winds >= 0.0 and final > 0.0, f"{fname}[{idx}]: negative mass")
            mb_rel = abs(init + added - prompt - winds - final) / (init + added + prompt + winds + final)
            require(mb_rel <= 5e-6, f"{fname}[{idx}]: mass balance rel err {mb_rel:.3e} > 5e-6")
            max_mb_rel = max(max_mb_rel, mb_rel)
            if ev == 0:
                n_zero += 1
                require(added == 0.0 and prompt == 0.0, f"{fname}[{idx}]: nonzero ejecta at events=0")
                z_err = abs(final - init * math.exp(-T * wr * math.sqrt(init / 100.0)))
                require(z_err <= 5e-4, f"{fname}[{idx}]: N=0 wind formula mismatch {z_err:.3e}")
                max_z_err = max(max_z_err, z_err)
            else:
                require(5.0 * ev - 1e-3 <= added <= 75.0 * ev + 1e-3, f"{fname}[{idx}]: added out of bounds")
                require(added - prompt >= 0.3 * added - 1e-3, f"{fname}[{idx}]: constructiveness violated")
                p_ratio = prompt / added
                require(p_ratio <= 0.5 + s + 1e-4, f"{fname}[{idx}]: prompt/added above upper bound")
                m_low = init * math.exp(-T * wr * math.sqrt((init + added) / 100.0))
                require(p_ratio >= (0.1 + s) * (m_low / (m_low + 75.0)) - 1e-4, f"{fname}[{idx}]: prompt/added below lower bound")
        global_max_mb_rel = max(global_max_mb_rel, max_mb_rel)
        global_max_z_err = max(global_max_z_err, max_z_err)
        total_records += len(reps)
        nz = [r for r in reps if r["events"] > 0]
        mean_n = statistics.mean(r["events"] for r in reps)
        z_n = (mean_n - lam * T) / math.sqrt(statistics.variance(r["events"] for r in reps) / len(reps))
        mean_add = statistics.mean(r["added"] for r in reps)
        z_add = (mean_add - lam * T * e_m2) / math.sqrt(statistics.variance(r["added"] for r in reps) / len(reps))
        require(abs(z_n) < 3.0 and abs(z_add) < 3.0, f"{fname}: z-score out of range")
        mean_pfrac = statistics.mean(r["prompt"] / r["added"] for r in nz)
        mean_mratio = statistics.mean(r["prompt"] / (r["added"] * (0.3 + r["loss_offset"])) for r in nz)
        require(mean_pfrac < 0.4 and mean_pfrac > prev_pfrac and mean_mratio > prev_mratio, f"{fname}: monotonicity failed")
        prev_pfrac, prev_mratio = mean_pfrac, mean_mratio
        shard_rows.append({"shard": sh, "rate": lam, "n_zero": n_zero, "mean_events": round(mean_n, 4),
                           "mean_added": round(mean_add, 2), "mean_pfrac": round(mean_pfrac, 4),
                           "mean_mratio": round(mean_mratio, 4)})
    return {"total_records": total_records, "global_max_mb_rel": global_max_mb_rel,
            "global_max_z_err": global_max_z_err, "shards": shard_rows}


def run_tamper_tests(repo_root):
    data_dir = repo_root / "data"
    raw_map = verify_manifest(data_dir)
    theory = verify_analytics()

    def mutate_shard(sh, fn):
        copied = dict(raw_map)
        key = f"results_{sh}.json"
        obj = json.loads(copied[key].decode("utf-8"))
        fn(obj)
        copied[key] = json.dumps(obj).encode("utf-8")
        return copied

    find_zero = lambda o: next(i for i, r in enumerate(o["replicas"]) if r["events"] == 0)
    find_nz = lambda o: next(i for i, r in enumerate(o["replicas"]) if r["events"] > 0)

    tests = [
        ("manifest_bad_sha", lambda tmp: (
            (tmp / "data" / "manifest.json").write_text(
                (tmp / "data" / "manifest.json").read_text().replace(
                    json.loads((tmp / "data" / "manifest.json").read_text())["files"][0]["gzip_sha256"], "0" * 64)
            ), verify_manifest(tmp / "data"))),
        ("mass_balance_drift", lambda _t: verify_dataset(
            mutate_shard(0, lambda o: o["replicas"][0].__setitem__("final", o["replicas"][0]["final"] + 0.05)), theory)),
        ("prompt_above_upper_bound", lambda _t: verify_dataset(
            mutate_shard(0, lambda o: (lambda r: (
                r.__setitem__("prompt", r["added"] * (0.5 + r["loss_offset"] + 0.02)),
                r.__setitem__("final", r["initial"] + r["added"] - r["prompt"] - r["winds"]),
            ))(o["replicas"][find_nz(o)])), theory)),
        ("destructive_collision_net_gain", lambda _t: verify_dataset(
            mutate_shard(1, lambda o: (lambda r: (
                r.__setitem__("prompt", r["added"] * 0.75),
                r.__setitem__("final", r["initial"] + r["added"] - r["prompt"] - r["winds"]),
            ))(o["replicas"][find_nz(o)])), theory)),
        ("loss_offset_out_of_range", lambda _t: verify_dataset(
            mutate_shard(0, lambda o: o["replicas"][0].__setitem__("loss_offset", 0.25)), theory)),
        ("wind_rate_out_of_range", lambda _t: verify_dataset(
            mutate_shard(0, lambda o: o["replicas"][0].__setitem__("wind_rate", 0.08)), theory)),
        ("initial_mass_out_of_range", lambda _t: verify_dataset(
            mutate_shard(0, lambda o: o["replicas"][0].__setitem__("initial", 65.0)), theory)),
        ("wrong_collision_rate", lambda _t: verify_dataset(
            mutate_shard(2, lambda o: o["replicas"][0].__setitem__("rate", 3)), theory)),
        ("wrong_seed", lambda _t: verify_dataset(
            mutate_shard(0, lambda o: o["replicas"][0].__setitem__("seed", 12345)), theory)),
        ("missing_replica", lambda _t: verify_dataset(
            mutate_shard(3, lambda o: o["replicas"].pop()), theory)),
        ("zero_event_bad_wind_mass", lambda _t: verify_dataset(
            mutate_shard(0, lambda o: (lambda r: (
                r.__setitem__("winds", r["winds"] + 0.01),
                r.__setitem__("final", r["final"] - 0.01),
            ))(o["replicas"][find_zero(o)])), theory)),
        ("zero_event_nonzero_added", lambda _t: verify_dataset(
            mutate_shard(0, lambda o: (lambda r: (
                r.__setitem__("added", 10.0),
                r.__setitem__("final", r["final"] + 10.0),
            ))(o["replicas"][find_zero(o)])), theory)),
    ]
    rejected = 0
    with tempfile.TemporaryDirectory() as td:
        tmp = pathlib.Path(td)
        shutil.copytree(data_dir, tmp / "data")
        for name, fn in tests:
            if name != "manifest_bad_sha":
                shutil.copy2(data_dir / "manifest.json", tmp / "data" / "manifest.json")
            try:
                fn(tmp)
            except VerificationError:
                rejected += 1
            else:
                raise VerificationError(f"tamper test failed to reject: {name}")
    return rejected, len(tests)


def verify_calibrated(repo_root):
    cal_dir = repo_root / "data_calibrated"
    manifest = json.loads((cal_dir / "manifest.json").read_text(encoding="utf-8"))
    require(manifest.get("problem_id") == "PC-008580", "calibrated manifest problem_id mismatch")
    expected = [
        "MLT++L.I_grid_massloss.csv.gz",
        "MLT++_grid_massloss.csv.gz",
        "NormalMLT_grid_massloss.csv.gz",
        "calibrated_results.json",
        "literature_calibration.json",
        "solve_calibrated.py",
    ]
    require(sorted(manifest["files"].keys()) == expected, "calibrated manifest file set mismatch")
    for fn in expected:
        b = (cal_dir / fn).read_bytes()
        e = manifest["files"][fn]
        require(len(b) == e["bytes"] and hashlib.sha256(b).hexdigest() == e["sha256"], f"calibrated digest mismatch: {fn}")

    res = json.loads((cal_dir / "calibrated_results.json").read_text(encoding="utf-8"))
    b = res["benchmarks_reproduced"]
    # Independently check RG25 30+1008.7 single collision directly from gzipped published CSV!
    sys.path.insert(0, str(cal_dir))
    import solve_calibrated as sc  # noqa: E402
    g_mlt = sc.RG25Grid(str(cal_dir / "NormalMLT_grid_massloss.csv.gz"))
    loss_check = g_mlt.loss_msun(30.0, 1008.6778363320084)
    require(abs(loss_check - 141.404) < 0.01, f"RG25 benchmark mismatch: {loss_check}")
    require(abs(b["RG25_30_on_1008p7_NormalMLT_Mloss_Msun"] - loss_check) < 0.01, "stored RG25 benchmark mismatch")
    require(abs(b["Rantala26_AppendixA_doubling_floss_cumu_C0.3"] - 0.214) < 0.002, "Rantala+2026 Appendix A mismatch")
    require(b["GP26_v100_C_vs_rp_slope"] < 0.0, "Expected negative head-on-to-grazing slope in GP26 SPH data")

    # Verify exact mass balance & physical signatures across all scenarios
    scens = {s["name"]: s for s in res["scenarios"]}
    require(len(scens) == 17, f"Expected 17 calibrated scenarios, got {len(scens)}")
    for s in res["scenarios"]:
        require(s["max_mass_balance_rel"] < 1e-9, f"Calibrated mass balance too large in {s['name']}")
        bal = abs(s["M0_Msun"] + s["mean_M_add_Msun"] + s["mean_M_acc_Msun"]
                  - s["mean_M_prompt_Msun"] - s["mean_M_wind_Msun"] - s["mean_M_final_Msun"])
        require(bal < 0.2, f"Mean mass balance mismatch in {s['name']}: {bal}")

    # Verify net mass loss IS realized (unlike legacy model where it was impossible)
    require(scens["S4b_RG25_NormalMLT_Macc0_R60x_seg"]["net_loss_event_fraction"] > 0.10, "Expected >10% net-loss events in S4b")
    require(scens["S4b_RG25_NormalMLT_Macc0_R60x_seg"]["mean_prompt_over_added"] > 1.0, "Expected net-destructive collisions in S4b")
    require(scens["S1r_GP26_SPH_Runaway_Z0.01"]["net_loss_event_fraction"] > 0.0, "Expected SPH net-loss events in S1r")
    require(scens["S2r_Rantala26_Runaway_Z0.01"]["mean_prompt_loss_share"] > scens["S3r_Rantala26_Runaway_Z0.10"]["mean_prompt_loss_share"]
            > scens["S3c_Rantala26_Runaway_Z1.00"]["mean_prompt_loss_share"],
            "Expected prompt share to decrease monotonically with increasing metallicity Z")

    # Verify revision-2 audits: rate_boost sensitivity, one-factor ablations, S5c collisions OFF
    rb_list = res["rate_boost_sensitivity_S1r"]
    require([r["rate_boost"] for r in rb_list] == [1.0, 3.0, 6.0, 12.0], "Expected rate_boost in {1,3,6,12}")
    for r in rb_list:
        require(r["max_mass_balance_rel"] < 1e-9, f"Mass balance too large in {r['name']}")
    abl = {a["name"]: a for a in res["one_factor_ablations"]}
    require(len(abl) == 13, f"Expected 13 one-factor ablation runs, got {len(abl)}")
    for a in abl.values():
        require(a["max_mass_balance_rel"] < 1e-9, f"Mass balance too large in {a['name']}")
    # Independently recompute S5c collisions OFF via RK2
    m_off_chk, mw_off_chk, ma_off_chk = sc.step_wind_and_accretion(1000.0, 5.0 * sc.MYR_YR, 0.01, mdot_acc_yr=1e-2)
    off = res["rg25_revision2_audit"]["S5c_collisions_OFF"]
    require(abs(off["M_final_Msun"] - m_off_chk) < 0.05 and abs(off["M_wind_Msun"] - mw_off_chk) < 0.05,
            "S5c collisions-OFF RK2 mismatch")

    # Verify candidate.json alignment
    cand = json.loads((repo_root / "candidate.json").read_text(encoding="utf-8"))
    require(cand["problem_id"] == "PC-008580", "candidate.json problem_id mismatch")
    require(cand["calibrated_model"]["n_scenarios"] == 17, "candidate.json scenario count mismatch")
    require(cand["calibrated_model"]["S0r_to_S3c_rate_boost"] == 6.0, "candidate.json rate_boost mismatch")
    return res


def main():
    repo_root = pathlib.Path(__file__).resolve().parent
    raw_map = verify_manifest(repo_root / "data")
    theory = verify_analytics()
    audit = verify_dataset(raw_map, theory)
    rejected, total = run_tamper_tests(repo_root)
    cal = verify_calibrated(repo_root)

    print("PC-008580 VERIFICATION REPORT")
    print("=============================")
    print(f"legacy_manifest_files_verified: 6")
    print(f"legacy_records_verified: {audit['total_records']}")
    print(f"legacy_global_max_mass_balance_rel: {audit['global_max_mb_rel']:.6e} (limit=5.000000e-06)")
    print(f"legacy_tamper_tests_rejected: {rejected}/{total}")
    b = cal["benchmarks_reproduced"]
    print(f"calibrated_manifest_files_verified: 6")
    print(f"RG25_30_on_1008p7_NormalMLT_Mloss_Msun: {b['RG25_30_on_1008p7_NormalMLT_Mloss_Msun']:.3f} (paper=141.4)")
    print(f"Rantala26_AppendixA_doubling_floss_cumu: {b['Rantala26_AppendixA_doubling_floss_cumu_C0.3']:.4f} (paper=0.214)")
    print(f"GP26_v100_collaider: C_OLS={b['GP26_v100_C_OLS']:.5f} C_vs_rp_slope={b['GP26_v100_C_vs_rp_slope']:+.5f} merger_net_loss_frac={b['GP26_v100_merger_net_loss_frac']:.5f}")
    print("calibrated_scenarios:")
    for s in cal["scenarios"]:
        print(
            f"  {s['name']:36s} N={s['mean_events']:6.1f} nl_ev={100*s['net_loss_event_fraction']:5.2f}% "
            f"add={s['mean_M_add_Msun']:7.1f} acc={s['mean_M_acc_Msun']:7.1f} "
            f"pr={s['mean_M_prompt_Msun']:7.1f} wind={s['mean_M_wind_Msun']:8.1f} "
            f"Mf={s['mean_M_final_Msun']:8.1f} p/add={s['mean_prompt_over_added']:.3f} p_sh={s['mean_prompt_loss_share']:.3f}"
        )
    print("rate_boost_sensitivity_S1r:")
    for s in cal["rate_boost_sensitivity_S1r"]:
        print(f"  rb={s['rate_boost']:4.1f} N={s['mean_events']:6.1f} add={s['mean_M_add_Msun']:7.1f} Mf={s['mean_M_final_Msun']:7.1f} p/add={s['mean_prompt_over_added']:.3f} p_sh={s['mean_prompt_loss_share']:.3f}")
    print("one_factor_ablations (M0=1000, Macc=0, 3 Myr, Z=0.01, rb=1.0, seg 1-150):")
    for s in cal["one_factor_ablations"]:
        print(f"  {s['name']:26s} N={s['mean_events']:6.1f} nl_ev={100*s['net_loss_event_fraction']:5.2f}% add={s['mean_M_add_Msun']:7.1f} pr={s['mean_M_prompt_Msun']:7.1f} Mf={s['mean_M_final_Msun']:7.1f} p/add={s['mean_prompt_over_added']:.3f} p_sh={s['mean_prompt_loss_share']:.3f}")
    aud = cal["rg25_revision2_audit"]
    off = aud["S5c_collisions_OFF"]
    cmp_s = aud["S5c_collisions_ON_vs_OFF"]
    print(f"S5c_collisions_OFF: M_acc={off['M_acc_Msun']:.1f} M_wind={off['M_wind_Msun']:.1f} M_final={off['M_final_Msun']:.1f}")
    print(f"S5c_ON_vs_OFF: dM_final={cmp_s['delta_M_final_Msun']:+.1f} ({cmp_s['delta_M_final_pct']:+.2f}%) dM_unbound={cmp_s['delta_M_unbound_Msun']:+.1f} ({cmp_s['delta_M_unbound_pct']:+.2f}%) coll_gain_frac={cmp_s['collision_supply_frac_of_total_gain']:.4f} prompt_unbound_frac={cmp_s['prompt_ejecta_frac_of_total_unbound']:.6f}")
    print("status: PASS")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except VerificationError as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        raise SystemExit(1)
