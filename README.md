# PC-008580: Exact Mass-Budget Bounds, Stochastic Moments, and Full Archive Audit for the Synthetic Runaway Merger Ejecta Model

Partial, machine-verified analytical and audit contribution to Physics Commons problem **`PC-008580`** (*Collision ejecta and the final mass of runaway merger stars in metal-poor clusters*).

**Scope note:** The underlying simulation (`data/solve.cpp.gz`) is an exploratory synthetic piecewise-deterministic Markov process (PDMP) with Poisson collisions over `3 Myr` and a frozen wind law. **No calibrated astrophysical ejecta yields, hydrodynamic predictions, or pre-collapse black-hole seed masses are claimed.**

## Summary of Verified Results

1. **Theorem 1 (Exact accounting, bounds, and strict constructiveness):**
   - Exact conservation $M_0 + M_{\mathrm{add}} - M_{\mathrm{prompt}} - M_{\mathrm{wind}} = M_f$ with $0.1 + s \le f(s,b) \le 0.5 + s \subseteq [0.1, 0.7]$.
   - Every encounter is strictly constructive by construction: $\Delta M_{\mathrm{net}} = m_2 - f\mu > 0.3\,m_2 \ge 1.5\;M_\odot$ (destructive encounters cannot occur).
   - Two-sided per-replica ratio bounds $(0.1+s) M_{\min}/(M_{\min}+75) \le M_{\mathrm{prompt}}/M_{\mathrm{add}} \le 0.5+s$.
2. **Theorem 2 (Exact stochastic moments & large-mass limit):**
   - $N \sim \mathrm{Poisson}(3\lambda)$ for $\lambda \in \{1, 3, 5, 7\}\;\mathrm{Myr}^{-1}$; $\mathbb{E}[m_2] = 70/\ln 15 \approx 25.848856\;M_\odot$ ($\mathrm{SD} \approx 19.125660\;M_\odot$); Wald's identity $\mathbb{E}[M_{\mathrm{add}}] = 210\lambda/\ln 15$.
   - $\mathbb{E}[f] = 0.4$, $\mathrm{Var}(f) = 1/60$; the normalized ratio $\mathcal{R} = M_{\mathrm{prompt}}/[M_{\mathrm{add}}(0.3+s)]$ isolates the reduced-mass factor $\langle M/(M+m_2)\rangle \to 1^-$.
3. **Proposition 3 (Zero-event closed-form wind check):**
   - For $N=0$, $M_f = M_0\exp(-3 w_r \sqrt{M_0/100})$; verified across all 21 zero-event replicas in `results_0.json.gz` (`max err = 8.03e-05 M_sun`, pure 6-digit JSON rounding).
4. **Full 2,048-replica archive audit (`results_0.json.gz`–`results_3.json.gz`):**
   - Verified SHA-256 digests and byte lengths for all 6 compressed artifacts in `data/manifest.json`.
   - 0 schema, seed, bound, or conservation errors (`max rel residual = 2.60e-06 <= 5e-6`).
   - $\overline{M_{\mathrm{prompt}}/M_{\mathrm{add}}}$ rises monotonically from `0.2987` ($\lambda=1$) to `0.3358` ($\lambda=7$), all strictly below $\mathbb{E}[f] = 0.4$; prompt ejecta share of total mass loss rises from `58.4%` to `80.9%`.

## Reproduction

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Confirmed byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.

## Repository Contents

- `proof.md` — full derivations, proofs, audit table, scope limits, and verified references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`
- `candidate.json` — machine-readable summary of verified claims and audit metrics
- `log.md` — concise verification log
- `data/` — losslessly compressed (`gzip -9 -n`, `mtime=0`) source artifacts and `data/manifest.json`
