# PC-008580: Exact Mass-Budget Bounds, Stochastic Moments, and Full Archive Audit for the Synthetic Runaway Merger Ejecta Model

**Problem:** Physics Commons `PC-008580` (`PC-8580`) — *Collision ejecta and the final mass of runaway merger stars in metal-poor clusters*

**Status:** Partial, exploratory result (analytical bounds + exact stochastic moments + full 2,048-replica audit of the synthetic Poisson-collision / frozen-wind benchmark). **No calibrated astrophysical ejecta yields, hydrodynamic shock predictions, or pre-collapse black-hole seed masses are claimed.**

---

## 1. Model Definition (from `data/solve.cpp.gz`)

The function `merger(int idx)` evolves a single primary star mass $M(t)$ (in $M_\odot$) over a fixed horizon $T = 3\;\mathrm{Myr}$ as a piecewise-deterministic Markov process (PDMP):

- **Initial condition:** $M_0 = 70 + 30\,U_0 \in [70, 100]\;M_\odot$, where $U_0 \sim \mathrm{Uniform}(0,1)$.
- **Fixed replica parameters:**
  - Collision rate $\lambda = 1 + 2\,\mathrm{shard} \in \{1, 3, 5, 7\}\;\mathrm{Myr}^{-1}$ (four shards, 512 replicas each, 2,048 replicas total).
  - Wind rate coefficient $w_r = 0.01 + 0.05\,U_w \in [0.01, 0.06]\;\mathrm{Myr}^{-1}$.
  - Prompt-loss offset $s = 0.2\,U_s \in [0, 0.2]$.
- **Inter-collision wind evolution:** Over each waiting time $\Delta t = \min(T - t,\; -\lambda^{-1}\ln(1 - U_t))$, the mass decreases by
  $$m_{\mathrm{wind}} = M\left(1 - e^{-\Delta t\, w_r \sqrt{M/100}}\right), \qquad M \leftarrow M - m_{\mathrm{wind}}.$$
- **Instantaneous collision update (if $t < T - 10^{-10}$):**
  - Companion mass: $m_2 = 5 \cdot 15^{U_m} \in [5, 75]\;M_\odot$.
  - Reduced mass: $\mu = \dfrac{M m_2}{M + m_2}$.
  - Impact parameter proxy: $b = \sqrt{U_b} \in [0, 1]$ (so $b^2 \sim \mathrm{Uniform}(0, 1)$).
  - Prompt ejecta:
    $$\Delta M_{\mathrm{prompt}} = f(s, b)\,\mu, \qquad f(s, b) = 0.1 + s + 0.4\,b^2.$$
  - Mass update: $M \leftarrow M + m_2 - \Delta M_{\mathrm{prompt}}$.

Each replica records $(M_0, \lambda, w_r, s, N, M_{\mathrm{add}}, M_{\mathrm{prompt}}, M_{\mathrm{wind}}, M_f)$ with deterministic 64-bit Mersenne Twister seed $\mathrm{seed} = 8580 \times 10^9 + \mathrm{shard} \times 10^6 + i$.

---

## 2. Theorem 1 — Exact Mass Conservation, Positivity, and Strict Constructiveness

**Statement.** For every realization of the PDMP on $[0, T]$ with any finite number of collisions $N \ge 0$:

1. **Exact accounting:**
   $$M_0 + M_{\mathrm{add}} - M_{\mathrm{prompt}} - M_{\mathrm{wind}} = M_f,$$
   where $M_{\mathrm{add}} = \sum_{k=1}^N m_{2,k}$ and $M_{\mathrm{prompt}} = \sum_{k=1}^N f(s, b_k)\,\mu_k$.
2. **Universal prompt-loss factor bounds:**
   $$0.1 \le f(s, b) \le 0.7 \qquad \text{and conditionally} \qquad 0.1 + s \le f(s, b) \le 0.5 + s.$$
3. **Strict constructiveness (no destructive encounters):** For every collision with $M > 0$ and $m_2 \in [5, 75]\;M_\odot$,
   $$\Delta M_{\mathrm{net}} = m_2 - f(s,b)\,\mu = m_2\!\left(1 - f(s,b)\,\frac{M}{M + m_2}\right) > 0.3\,m_2 \ge 1.5\;M_\odot.$$
   Consequently, for every history with $N \ge 1$,
   $$M_{\mathrm{add}} - M_{\mathrm{prompt}} > 0.3\,M_{\mathrm{add}} \ge 1.5\,N\;M_\odot,$$
   and $M(t) > 0$ for all $t \in [0, T]$.
4. **Per-replica ratio bounds ($N \ge 1$):** Letting $M_{\min} = \inf_{t \in [0,T]} M(t)$,
   $$(0.1 + s)\,\frac{M_{\min}}{M_{\min} + 75} \le \frac{M_{\mathrm{prompt}}}{M_{\mathrm{add}}} \le 0.5 + s.$$

**Proof.**
1. Summing the telescoping increments $M_{t^+} - M_{t^-} = m_{2,k} - \Delta M_{\mathrm{prompt},k}$ at collisions and $M_{t_{k+1}^-} - M_{t_k^+} = -m_{\mathrm{wind},k}$ across wind intervals yields $M_f - M_0 = M_{\mathrm{add}} - M_{\mathrm{prompt}} - M_{\mathrm{wind}}$ identically.
2. Since $s \in [0, 0.2]$ and $b^2 \in [0, 1]$, $0.1 + s \le f(s, b) \le 0.5 + s \subseteq [0.1, 0.7]$.
3. For any $M > 0$ and $m_2 > 0$, $\frac{M}{M + m_2} < 1$, so $f(s,b)\frac{M}{M+m_2} < 0.7$, giving $\Delta M_{\mathrm{net}} > 0.3\,m_2 \ge 0.3 \times 5 = 1.5\;M_\odot$. Because wind updates multiply $M$ by $e^{-\Delta t\,w_r\sqrt{M/100}} > 0$ and collisions add strictly positive mass, $M(t) > 0$ throughout $[0, T]$.
4. Since $m_2 \le 75\;M_\odot$ and $x \mapsto x/(x + 75)$ is strictly increasing on $(0, \infty)$, every collision satisfies $\mu_k / m_{2,k} = M_k / (M_k + m_{2,k}) \ge M_{\min}/(M_{\min} + 75)$ and $\mu_k / m_{2,k} < 1$. Multiplying by the conditional bounds on $f(s, b_k)$, weighting by $m_{2,k}$, and summing over $k = 1, \dots, N$ yields the two-sided inequality. $\square$

---

## 3. Theorem 2 — Exact Stochastic Moments and Large-Mass Asymptotic Limit

**Statement.**
1. **Collision count:** Because waiting times are i.i.d. $\mathrm{Exp}(\lambda)$ over $[0, T]$ with $T = 3\;\mathrm{Myr}$,
   $$N \sim \mathrm{Poisson}(3\lambda), \qquad \mathbb{E}[N] = \mathrm{Var}(N) = 3\lambda \in \{3, 9, 15, 21\}.$$
2. **Companion mass:** $m_2 = 5 \cdot 15^U$ is log-uniform on $[5, 75]\;M_\odot$ with density $p(m_2) = (m_2 \ln 15)^{-1}$, giving
   $$\mathbb{E}[m_2] = \frac{70}{\ln 15} \approx 25.848856\;M_\odot, \qquad \mathbb{E}[m_2^2] = \frac{2800}{\ln 15} \approx 1033.954242\;M_\odot^2,$$
   and standard deviation $\mathrm{SD}[m_2] \approx 19.125660\;M_\odot$.
3. **Expected added mass (Wald's identity):** Since $(m_{2,k})$ are independent of $N$,
   $$\mathbb{E}[M_{\mathrm{add}}] = \mathbb{E}[N]\,\mathbb{E}[m_2] = \frac{210\,\lambda}{\ln 15} \approx \{77.55,\; 232.64,\; 387.73,\; 542.83\}\;M_\odot.$$
4. **Prompt-loss factor:** Since $s \sim \mathrm{Uniform}(0, 0.2)$ and $b^2 \sim \mathrm{Uniform}(0, 1)$ are independent,
   $$\mathbb{E}[f \mid s] = 0.3 + s, \qquad \mathbb{E}[f] = 0.4, \qquad \mathrm{Var}(f) = \frac{0.4^2}{12} + \frac{0.2^2}{12} = \frac{1}{60} \approx 0.016667.$$
5. **Large-mass limit:** As $M / m_2 \to \infty$, $\mu / m_2 = M / (M + m_2) \to 1^-$ monotonically, so the normalized prompt-ejecta factor
   $$\mathcal{R} = \frac{M_{\mathrm{prompt}}}{M_{\mathrm{add}}(0.3 + s)}$$
   measures the effective mass-ratio suppression $\langle M / (M + m_2) \rangle$ and approaches $1$ from below, while $\mathbb{E}[M_{\mathrm{prompt}} / M_{\mathrm{add}}]$ approaches $\mathbb{E}[f] = 0.4$ from below.

---

## 4. Proposition 3 — Exact Zero-Event Solution and Rounding Tolerance

For any replica with $N = 0$ (exact probability $e^{-3\lambda}$; at $\lambda = 1$, $e^{-3} \approx 0.04979$, observed $21/512 = 0.04102$), $M_{\mathrm{add}} = M_{\mathrm{prompt}} = 0$ and the final mass is given in exact closed form by
$$M_f^{(N=0)} = M_0 \exp\!\left(-3 w_r \sqrt{M_0 / 100}\right).$$

Because `solve.cpp` writes JSON numbers with default `std::ostringstream` precision (6 significant digits), the observed mass-balance residual satisfies the relative bound
$$\frac{|M_0 + M_{\mathrm{add}} - M_{\mathrm{prompt}} - M_{\mathrm{wind}} - M_f|}{M_0 + M_{\mathrm{add}} + M_{\mathrm{prompt}} + M_{\mathrm{wind}} + M_f} \le 5 \times 10^{-6}.$$
The internal double-precision check in `solve.cpp` enforces absolute balance error $< 10^{-8}\;M_\odot$.

---

## 5. Full Archive Audit (2,048 Replicas)

Verified independently by `verify.py` (pure Python 3 standard library, zero external dependencies):

| Shard | $\lambda$ ($\mathrm{Myr}^{-1}$) | Replicas | $N=0$ | $\bar{N}$ (th., $z$) | $\bar{M}_{\mathrm{add}}$ (th., $z$) | $\bar{M}_{\mathrm{prompt}}$ | $\bar{M}_{\mathrm{wind}}$ | $\bar{M}_f$ | $\overline{M_{\mathrm{prompt}}/M_{\mathrm{add}}}$ | $\overline{\mathcal{R}}$ | Prompt loss share |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 512 | 21 | 3.0449 (3, +0.59) | 78.59 (77.55, +0.42) | 22.79 | 12.34 | 128.17 | 0.2987 | 0.7512 | 0.5843 |
| 1 | 3 | 512 | 0 | 8.9590 (9, −0.31) | 229.72 (232.64, −0.71) | 71.77 | 20.94 | 222.01 | 0.3132 | 0.7903 | 0.7671 |
| 2 | 5 | 512 | 0 | 15.1309 (15, +0.75) | 385.91 (387.73, −0.34) | 128.61 | 31.91 | 310.59 | 0.3316 | 0.8194 | 0.7981 |
| 3 | 7 | 512 | 0 | 20.9805 (21, −0.09) | 535.81 (542.83, −1.06) | 180.31 | 42.83 | 397.18 | 0.3358 | 0.8456 | 0.8085 |

All masses are in $M_\odot$. Checks passed with **zero violations** across all 2,048 replicas:
- Exact manifest SHA-256 and byte counts (both compressed and raw) for all 6 artifacts.
- Global maximum relative mass-balance residual: `2.60e-06` (limit `5.00e-06`).
- Maximum $N=0$ closed-form wind error (21 replicas in shard 0): `8.03e-05` $M_\odot$ (pure 6-digit JSON rounding).
- 0 violations of strict constructiveness ($M_{\mathrm{add}} - M_{\mathrm{prompt}} \ge 0.3\,M_{\mathrm{add}}$) or conditional ratio bounds.
- Strictly monotonic growth of both $\overline{M_{\mathrm{prompt}}/M_{\mathrm{add}}}$ (all $< \mathbb{E}[f] = 0.4$) and the reduced-mass factor $\overline{\mathcal{R}}$ (`0.7512` → `0.8456`) with collision rate $\lambda$.
- Prompt collisional ejecta dominates the total mass loss budget at all rates (`58.4%` at $\lambda=1$ rising to `80.9%` at $\lambda=7$).
- **12/12** fail-closed tamper tests rejected on isolated temporary copies.

---

## 6. Scope Limits and What Remains Open

This contribution is strictly a **synthetic sensitivity and accounting verification**, not a physical prediction for real metal-poor star clusters:
- No hydrodynamics (SPH or grid) of multiple stellar impacts or envelope shock heating/re-equilibration.
- No stellar structure or radius evolution (no thermal bloating between impacts).
- No mass-dependent gravitational focusing in the collision rate $\lambda$ (held constant per shard).
- No metallicity-dependent stellar wind prescription (frozen fractional rate $w_r\sqrt{M/100}$).
- Because $0.1 \le f(s,b) \le 0.7$ and $\mu < m_2$, **destructive encounters are impossible by construction** in this toy model.

The full open question in `PC-008580`—quantifying collision-induced prompt ejecta and pre-collapse bound mass across self-consistent hydrodynamic sequences in metal-poor young dense clusters—remains open.

---

## 7. Verified References

1. M. Volonteri, M. Habouzit, and M. Colpi, *"The origins of massive black holes,"* Nature Reviews Physics **3**, 732–743 (2021), [arXiv:2110.10175](https://arxiv.org/abs/2110.10175).
2. A. Rantala, T. Naab, N. Lahén, K. Reuter, M. Rampp, M. Chruślińska, and B. Reinoso, *"FROST-CLUSTERS -- III. Metallicity-dependent intermediate mass black hole formation by runaway collisions in dense star clusters,"* MNRAS (2026), [arXiv:2601.07917](https://arxiv.org/abs/2601.07917).
3. L. Ramírez-Galeano, C. Charbonnel, T. Fragos, Z. Tazakkati, J. Roman-Garza, and M. Gieles, *"Collision-induced mass loss and mass gain on an extremely massive star. An analytical approach and a static proto-globular cluster test-case,"* Astronomy & Astrophysics (2025), [arXiv:2506.12132](https://arxiv.org/abs/2506.12132).
4. E. González Prieto, J. C. Lombardi Jr., S. C. Rose, C. F. A. Gibson, C. E. O'Connor, T. Starkenburg, F. Kıroğlu, K. Kremer, T. C. Sand, and F. A. Rasio, *"Machine Learning Methods for Stellar Collisions. I. Predicting Outcomes of SPH Simulations,"* ApJ **1005**, 131 (2026), [doi:10.3847/1538-4357/ae6585](https://doi.org/10.3847/1538-4357/ae6585).
5. C. E. Williams, S. Naoz, S. C. Rose, et al., *"A cosmological framework for stellar collisions at high redshift in proto-globular clusters, nuclear star clusters, and Little Red Dots,"* ApJ (2026), [arXiv:2603.26872](https://arxiv.org/abs/2603.26872).
