# Verification Log — PC-008580

- Compressed 6 source artifacts (`problem.json`, `solve.cpp`, `results_0.json`–`results_3.json`) into `data/` with deterministic `gzip -9 -n` (`mtime=0`) and recorded raw and compressed SHA-256 digests in `data/manifest.json`.
- Omitted internal batch-scheduler scripts (`scheduler batch script`), compiled binary (`solve`), Slurm output/error logs (`pack-*.out`, `pack-*.err`), and auxiliary marker files (`glass`, `stage.txt`).
- Verified all 5 literature references (`arXiv:2110.10175`, `arXiv:2601.07917`, `arXiv:2506.12132`, `doi:10.3847/1538-4357/ae6585`, `arXiv:2603.26872`) for exact authors, titles, venues, and identifiers.
- Derived and verified Theorem 1 (exact mass conservation, universal bounds $0.1+s \le f(s,b) \le 0.5+s \subseteq [0.1,0.7]$, strict constructiveness $\Delta M_{\mathrm{net}} > 0.3\,m_2 \ge 1.5\;M_\odot$, per-replica ratio bounds), Theorem 2 (Poisson collision counts, log-uniform companion mass moments via exact formula and composite Simpson rule, Wald's identity, loss-factor moments, large-mass reduced-mass limit), and Proposition 3 (exact $N=0$ closed-form wind solution and 6-significant-digit JSON rounding bound).
- Audited all 2,048 replicas across `results_0.json.gz`–`results_3.json.gz` with 0 errors and verified 12/12 fail-closed tamper tests in `verify.py`.
- Confirmed byte-identical output across two consecutive runs of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` and wrote `check_output.txt` and `candidate.json`.
