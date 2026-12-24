#!/usr/bin/env python3
"""Self-contained pure-stdlib verifier for PC-008580 (runaway merger ejecta).

Verifies:
1. Deterministic SHA-256 and byte counts of all compressed artifacts in data/manifest.json.
2. Exact analytical identities and bounds for the synthetic PDMP in solve.cpp.
3. All 2,048 Monte Carlo replicas across results_0.json.gz .. results_3.json.gz.
4. 12/12 fail-closed tamper tests on isolated temporary copies.
"""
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
        gz_sha = hashlib.sha256(gz_bytes).hexdigest()
        require(gz_sha == entry["gzip_sha256"], f"gzip sha256 mismatch: {entry['file']}")
        raw_bytes = gzip.decompress(gz_bytes)
        require(len(raw_bytes) == entry["raw_bytes"], f"raw byte mismatch: {entry['file']}")
        raw_sha = hashlib.sha256(raw_bytes).hexdigest()
        require(raw_sha == entry["raw_sha256"], f"raw sha256 mismatch: {entry['file']}")
        raw_map[entry["source_file"]] = raw_bytes
    return raw_map


def verify_analytics():
    # Theorem 1: exact loss-factor bounds and strict constructiveness.
    for s_i in range(21):
        s = 0.01 * s_i
        for b_i in range(21):
            b = 0.05 * b_i
            f = 0.1 + s + 0.4 * b * b
            require(0.1 - 1e-15 <= f <= 0.7 + 1e-15, f"f out of [0.1, 0.7]: {f}")
            for M in (5.0, 70.0, 100.0, 300.0, 1000.0):
                for m2 in (5.0, 15.0, 45.0, 75.0):
                    mu = M * m2 / (M + m2)
                    net = m2 - f * mu
                    require(net > 0.3 * m2 - 1e-12, f"constructiveness bound failed: {net}")
                    require(net >= 1.5 - 1e-12, f"minimum net gain bound failed: {net}")

    # Theorem 2: exact moments of companion mass m2 = 5 * 15^U and f = 0.1 + s + 0.4*U_b.
    ln15 = math.log(15.0)
    e_m2 = (75.0 - 5.0) / ln15
    e_m2_sq = (75.0 * 75.0 - 5.0 * 5.0) / (2.0 * ln15)
    var_m2 = e_m2_sq - e_m2 * e_m2
    # Cross-check by composite Simpson rule on u in [0, 1] with N = 2000 subintervals.
    n_grid = 2000
    h = 1.0 / n_grid
    s1 = s2 = 0.0
    for k in range(n_grid + 1):
        w = 1.0 if k in (0, n_grid) else (4.0 if k % 2 == 1 else 2.0)
        m2 = 5.0 * (15.0 ** (k * h))
        s1 += w * m2
        s2 += w * m2 * m2
    s1 *= h / 3.0
    s2 *= h / 3.0
    require(abs(s1 - e_m2) < 1e-10, f"Simpson E[m2] mismatch: {s1} vs {e_m2}")
    require(abs(s2 - e_m2_sq) < 1e-8, f"Simpson E[m2^2] mismatch: {s2} vs {e_m2_sq}")

    e_f = 0.1 + 0.1 + 0.2
    var_f = (0.4 * 0.4) / 12.0 + (0.2 * 0.2) / 12.0
    require(abs(e_f - 0.4) < 1e-15, "E[f] != 0.4")
    require(abs(var_f - 1.0 / 60.0) < 1e-15, "Var[f] != 1/60")

    return {
        "E_m2": e_m2,
        "SD_m2": math.sqrt(var_m2),
        "E_f": e_f,
        "SD_f": math.sqrt(var_f),
    }


def verify_dataset(raw_map, theory):
    T = 3.0
    e_m2 = theory["E_m2"]
    expected_keys = {
        "seed", "initial", "rate", "wind_rate", "loss_offset",
        "events", "added", "prompt", "winds", "final",
    }

    total_records = 0
    global_max_mb_rel = 0.0
    global_max_z_err = 0.0
    shard_rows = []
    prev_pfrac = -1.0
    prev_mass_ratio = -1.0

    for sh in range(4):
        fname = f"results_{sh}.json"
        require(fname in raw_map, f"missing {fname}")
        obj = json.loads(raw_map[fname].decode("utf-8"))
        require(obj.get("pc") == 8580, f"{fname}: pc != 8580")
        require(obj.get("shard") == sh, f"{fname}: shard != {sh}")
        require(obj.get("target") == 512, f"{fname}: target != 512")
        reps = obj.get("replicas")
        require(isinstance(reps, list) and len(reps) == 512, f"{fname}: expected 512 replicas")

        lam = 1 + 2 * sh
        max_mb_abs = 0.0
        max_mb_rel = 0.0
        max_z_err = 0.0
        n_zero = 0

        for idx, r in enumerate(reps):
            require(isinstance(r, dict) and set(r.keys()) == expected_keys, f"{fname}[{idx}]: bad keys")
            expected_seed = 8580 * 1_000_000_000 + sh * 1_000_000 + idx
            require(r["seed"] == expected_seed, f"{fname}[{idx}]: seed mismatch")
            require(r["rate"] == lam, f"{fname}[{idx}]: rate mismatch")

            init = float(r["initial"])
            wr = float(r["wind_rate"])
            s = float(r["loss_offset"])
            ev = r["events"]
            added = float(r["added"])
            prompt = float(r["prompt"])
            winds = float(r["winds"])
            final = float(r["final"])

            require(isinstance(ev, int) and ev >= 0, f"{fname}[{idx}]: bad events")
            require(70.0 <= init <= 100.0, f"{fname}[{idx}]: initial out of [70, 100]")
            require(0.01 <= wr <= 0.06, f"{fname}[{idx}]: wind_rate out of [0.01, 0.06]")
            require(0.0 <= s <= 0.2, f"{fname}[{idx}]: loss_offset out of [0, 0.2]")
            require(added >= 0.0 and prompt >= 0.0 and winds >= 0.0 and final > 0.0,
                    f"{fname}[{idx}]: negative mass term")

            mb_abs = abs(init + added - prompt - winds - final)
            scale = init + added + prompt + winds + final
            mb_rel = mb_abs / scale
            # solve.cpp outputs default ostringstream precision (6 significant digits).
            require(mb_rel <= 5e-6, f"{fname}[{idx}]: mass balance rel err {mb_rel:.3e} > 5e-6")
            max_mb_abs = max(max_mb_abs, mb_abs)
            max_mb_rel = max(max_mb_rel, mb_rel)

            if ev == 0:
                n_zero += 1
                require(added == 0.0 and prompt == 0.0, f"{fname}[{idx}]: nonzero ejecta at events=0")
                exact_final = init * math.exp(-T * wr * math.sqrt(init / 100.0))
                z_err = abs(final - exact_final)
                require(z_err <= 5e-4, f"{fname}[{idx}]: N=0 wind formula mismatch {z_err:.3e}")
                max_z_err = max(max_z_err, z_err)
            else:
                require(5.0 * ev - 1e-3 <= added <= 75.0 * ev + 1e-3,
                        f"{fname}[{idx}]: added outside [5*N, 75*N]")
                net = added - prompt
                require(net >= 0.3 * added - 1e-3,
                        f"{fname}[{idx}]: constructiveness violated (net={net}, added={added})")
                p_ratio = prompt / added
                require(p_ratio <= 0.5 + s + 1e-4,
                        f"{fname}[{idx}]: prompt/added={p_ratio:.5f} > 0.5+s={0.5+s:.5f}")
                # Guaranteed lower bound on M(t): collisions only add net mass; wind <= wr*sqrt((init+added)/100).
                m_low = init * math.exp(-T * wr * math.sqrt((init + added) / 100.0))
                lb = (0.1 + s) * (m_low / (m_low + 75.0))
                require(p_ratio >= lb - 1e-4,
                        f"{fname}[{idx}]: prompt/added={p_ratio:.5f} < lb={lb:.5f}")

        global_max_mb_rel = max(global_max_mb_rel, max_mb_rel)
        global_max_z_err = max(global_max_z_err, max_z_err)
        total_records += len(reps)

        events_list = [r["events"] for r in reps]
        added_list = [r["added"] for r in reps]
        prompt_list = [r["prompt"] for r in reps]
        winds_list = [r["winds"] for r in reps]
        final_list = [r["final"] for r in reps]
        nz = [r for r in reps if r["events"] > 0]

        mean_n = statistics.mean(events_list)
        se_n = math.sqrt(statistics.variance(events_list) / len(reps))
        e_n = lam * T
        z_n = (mean_n - e_n) / se_n
        require(abs(z_n) < 3.0, f"{fname}: Poisson count z-score {z_n:.2f} too large")

        mean_add = statistics.mean(added_list)
        se_add = math.sqrt(statistics.variance(added_list) / len(reps))
        e_add = e_n * e_m2
        z_add = (mean_add - e_add) / se_add
        require(abs(z_add) < 3.0, f"{fname}: Wald added-mass z-score {z_add:.2f} too large")

        mean_pfrac = statistics.mean(r["prompt"] / r["added"] for r in nz)
        mean_mratio = statistics.mean(r["prompt"] / (r["added"] * (0.3 + r["loss_offset"])) for r in nz)
        require(mean_pfrac < 0.4, f"{fname}: mean prompt/added {mean_pfrac:.4f} >= E[f]=0.4")
        require(mean_pfrac > prev_pfrac, f"{fname}: mean prompt/added not strictly increasing")
        require(mean_mratio > prev_mass_ratio, f"{fname}: mass-ratio factor not strictly increasing")
        prev_pfrac = mean_pfrac
        prev_mass_ratio = mean_mratio

        mean_pshare = statistics.mean(r["prompt"] / (r["prompt"] + r["winds"]) for r in reps)

        shard_rows.append({
            "shard": sh,
            "rate": lam,
            "n_replicas": len(reps),
            "n_zero": n_zero,
            "mean_events": round(mean_n, 4),
            "expected_events": e_n,
            "z_events": round(z_n, 2),
            "mean_added": round(mean_add, 2),
            "expected_added": round(e_add, 2),
            "z_added": round(z_add, 2),
            "mean_prompt": round(statistics.mean(prompt_list), 2),
            "mean_winds": round(statistics.mean(winds_list), 2),
            "mean_final": round(statistics.mean(final_list), 2),
            "mean_prompt_over_added": round(mean_pfrac, 4),
            "mean_mass_ratio_factor": round(mean_mratio, 4),
            "mean_prompt_loss_share": round(mean_pshare, 4),
            "max_mass_balance_abs": round(max_mb_abs, 6),
            "max_mass_balance_rel": round(max_mb_rel, 8),
            "max_zero_event_wind_err": round(max_z_err, 6),
        })

    return {
        "total_records": total_records,
        "global_max_mb_rel": global_max_mb_rel,
        "global_max_z_err": global_max_z_err,
        "shards": shard_rows,
    }


def run_tamper_tests(repo_root):
    """Verify 12 isolated mutations are all rejected fail-closed."""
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

    def find_zero_idx(obj):
        return next(i for i, r in enumerate(obj["replicas"]) if r["events"] == 0)

    def find_nz_idx(obj):
        return next(i for i, r in enumerate(obj["replicas"]) if r["events"] > 0)

    tests = [
        ("manifest_bad_sha", lambda tmp: (
            (tmp / "data" / "manifest.json").write_text(
                (tmp / "data" / "manifest.json").read_text().replace(
                    json.loads((tmp / "data" / "manifest.json").read_text())["files"][0]["gzip_sha256"],
                    "0" * 64,
                )
            ),
            verify_manifest(tmp / "data"),
        )),
        ("mass_balance_drift", lambda _t: verify_dataset(
            mutate_shard(0, lambda o: o["replicas"][0].__setitem__("final", o["replicas"][0]["final"] + 0.05)),
            theory,
        )),
        ("prompt_above_upper_bound", lambda _t: verify_dataset(
            mutate_shard(0, lambda o: (lambda r: (
                r.__setitem__("prompt", r["added"] * (0.5 + r["loss_offset"] + 0.02)),
                r.__setitem__("final", r["initial"] + r["added"] - r["prompt"] - r["winds"]),
            ))(o["replicas"][find_nz_idx(o)])),
            theory,
        )),
        ("destructive_collision_net_gain", lambda _t: verify_dataset(
            mutate_shard(1, lambda o: (lambda r: (
                r.__setitem__("prompt", r["added"] * 0.75),
                r.__setitem__("final", r["initial"] + r["added"] - r["prompt"] - r["winds"]),
            ))(o["replicas"][find_nz_idx(o)])),
            theory,
        )),
        ("loss_offset_out_of_range", lambda _t: verify_dataset(
            mutate_shard(0, lambda o: o["replicas"][0].__setitem__("loss_offset", 0.25)),
            theory,
        )),
        ("wind_rate_out_of_range", lambda _t: verify_dataset(
            mutate_shard(0, lambda o: o["replicas"][0].__setitem__("wind_rate", 0.08)),
            theory,
        )),
        ("initial_mass_out_of_range", lambda _t: verify_dataset(
            mutate_shard(0, lambda o: o["replicas"][0].__setitem__("initial", 65.0)),
            theory,
        )),
        ("wrong_collision_rate", lambda _t: verify_dataset(
            mutate_shard(2, lambda o: o["replicas"][0].__setitem__("rate", 3)),
            theory,
        )),
        ("wrong_seed", lambda _t: verify_dataset(
            mutate_shard(0, lambda o: o["replicas"][0].__setitem__("seed", 12345)),
            theory,
        )),
        ("missing_replica", lambda _t: verify_dataset(
            mutate_shard(3, lambda o: o["replicas"].pop()),
            theory,
        )),
        ("zero_event_bad_wind_mass", lambda _t: verify_dataset(
            mutate_shard(0, lambda o: (lambda r: (
                r.__setitem__("winds", r["winds"] + 0.01),
                r.__setitem__("final", r["final"] - 0.01),
            ))(o["replicas"][find_zero_idx(o)])),
            theory,
        )),
        ("zero_event_nonzero_added", lambda _t: verify_dataset(
            mutate_shard(0, lambda o: (lambda r: (
                r.__setitem__("added", 10.0),
                r.__setitem__("final", r["final"] + 10.0),
            ))(o["replicas"][find_zero_idx(o)])),
            theory,
        )),
    ]

    rejected = 0
    with tempfile.TemporaryDirectory() as td:
        tmp = pathlib.Path(td)
        shutil.copytree(data_dir, tmp / "data")
        for name, fn in tests:
            # Reset manifest before manifest test or each run.
            if name != "manifest_bad_sha":
                shutil.copy2(data_dir / "manifest.json", tmp / "data" / "manifest.json")
            try:
                fn(tmp)
            except VerificationError:
                rejected += 1
            else:
                raise VerificationError(f"tamper test failed to reject: {name}")
    return rejected, len(tests)


def main():
    repo_root = pathlib.Path(__file__).resolve().parent
    raw_map = verify_manifest(repo_root / "data")
    theory = verify_analytics()
    audit = verify_dataset(raw_map, theory)
    rejected, total = run_tamper_tests(repo_root)

    print("PC-008580 VERIFICATION REPORT")
    print("=============================")
    print(f"manifest_files_verified: 6")
    print(f"records_verified: {audit['total_records']}")
    print(f"exact_E_m2_Msun: {theory['E_m2']:.6f} (SD={theory['SD_m2']:.6f})")
    print(f"exact_E_loss_factor: {theory['E_f']:.6f} (SD={theory['SD_f']:.6f})")
    print(f"global_max_mass_balance_rel: {audit['global_max_mb_rel']:.6e} (limit=5.000000e-06)")
    print(f"global_max_zero_event_wind_err_Msun: {audit['global_max_z_err']:.6e} (limit=5.000000e-04)")
    print("shard_summary:")
    for row in audit["shards"]:
        print(
            f"  shard={row['shard']} rate={row['rate']} N_mean={row['mean_events']:.4f} "
            f"(th={row['expected_events']}, z={row['z_events']:+.2f}) "
            f"add_mean={row['mean_added']:.2f} (th={row['expected_added']:.2f}, z={row['z_added']:+.2f}) "
            f"prompt_mean={row['mean_prompt']:.2f} wind_mean={row['mean_winds']:.2f} "
            f"final_mean={row['mean_final']:.2f} p/add={row['mean_prompt_over_added']:.4f} "
            f"mass_ratio_fac={row['mean_mass_ratio_factor']:.4f} "
            f"p_share={row['mean_prompt_loss_share']:.4f} n_zero={row['n_zero']}"
        )
    print(f"tamper_tests_rejected: {rejected}/{total}")
    print("status: PASS")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except VerificationError as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        raise SystemExit(1)
