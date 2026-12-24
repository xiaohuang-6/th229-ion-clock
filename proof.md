# PC-004883: Exact Hyperfine Identifiability, Common-Mode Trap-Shift Leakage, and Rank-Deficiency Thresholds for Trapped $^{229}\mathrm{Th}^{3+}$

**Problem:** Physics Commons `PC-4883` (`PC-004883`) — *Direct measurement of the nuclear clock transition in trapped $^{229}\mathrm{Th}^{3+}$*.
**Scope:** Exact mathematical-physics partial result (linear hyperfine inversion, unit-gain common-mode shift leakage, complete rational subset rank classification) and full audit of a 5,120-row synthetic Monte Carlo archive. **No experimental measurement of $\nu_0$ is claimed**; direct VUV laser spectroscopy of laser-cooled $^{229}\mathrm{Th}^{3+}$ near $2,020,407,114(70)\text{ MHz}$ remains open.

---

## 1. Physical Model and Exact Casimir Design Matrix

Consider the nuclear clock transition in trapped $^{229}\mathrm{Th}^{3+}$ in the ground electronic state $5f\,{}^2F_{5/2}$ ($J = 5/2$) connecting the nuclear ground state ($I_g = 5/2^+$, $F_g \in \{0,1,2,3,4,5\}$) to the nuclear isomeric state ($I_e = 3/2^+$, $F_e \in \{1,2,3,4\}$).

Under the standard first-order magnetic-dipole ($A$) and electric-quadrupole ($B$) hyperfine Hamiltonian, each level $(I, F)$ shifts from its hyperfine-free energy by
$$
E_{\mathrm{hfs}}(I, F) = A\, c_A(I, F) + B\, c_B(I, F),
$$
where $K = F(F+1) - I(I+1) - J(J+1)$,
$$
c_A(I, F) = \frac{K}{2}, \qquad
c_B(I, F) = \frac{\frac{3}{4}K(K+1) - I(I+1)J(J+1)}{2I(2I-1)J(2J-1)}.
$$

Exact rational arithmetic confirms the weighted hyperfine centroid sum rules for both nuclear manifolds:
$$
\sum_{F_g=0}^{5}(2F_g+1)\,c_A(\tfrac{5}{2}, F_g) = 0, \qquad
\sum_{F_g=0}^{5}(2F_g+1)\,c_B(\tfrac{5}{2}, F_g) = 0,
$$
$$
\sum_{F_e=1}^{4}(2F_e+1)\,c_A(\tfrac{3}{2}, F_e) = 0, \qquad
\sum_{F_e=1}^{4}(2F_e+1)\,c_B(\tfrac{3}{2}, F_e) = 0.
$$

There are exactly **12** magnetic-dipole-allowed ($\Delta F \in \{-1, 0, +1\}$) transitions between $(I_g, F_g)$ and $(I_e, F_e)$. For the parameter vector $\theta = (\nu_0, A_e, B_e, A_g, B_g)^T$, the noiseless line frequencies satisfy $\nu = A\theta$ with exact rational design matrix $A \in \mathbb{Q}^{12 \times 5}$:

| Index | $F_g \to F_e$ | $\Delta F$ | $1$ | $c_A(I_e, F_e)$ | $c_B(I_e, F_e)$ | $-c_A(I_g, F_g)$ | $-c_B(I_g, F_g)$ |
|---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| 0 | $0 \to 1$ | $+1$ | $1$ | $-21/4$ | $7/10$ | $35/4$ | $-7/10$ |
| 1 | $1 \to 1$ | $0$ | $1$ | $-21/4$ | $7/10$ | $31/4$ | $-23/50$ |
| 2 | $1 \to 2$ | $+1$ | $1$ | $-13/4$ | $-1/10$ | $31/4$ | $-23/50$ |
| 3 | $2 \to 1$ | $-1$ | $1$ | $-21/4$ | $7/10$ | $23/4$ | $-7/100$ |
| 4 | $2 \to 2$ | $0$ | $1$ | $-13/4$ | $-1/10$ | $23/4$ | $-7/100$ |
| 5 | $2 \to 3$ | $+1$ | $1$ | $-1/4$ | $-11/20$ | $23/4$ | $-7/100$ |
| 6 | $3 \to 2$ | $-1$ | $1$ | $-13/4$ | $-1/10$ | $11/4$ | $29/100$ |
| 7 | $3 \to 3$ | $0$ | $1$ | $-1/4$ | $-11/20$ | $11/4$ | $29/100$ |
| 8 | $3 \to 4$ | $+1$ | $1$ | $15/4$ | $1/4$ | $11/4$ | $29/100$ |
| 9 | $4 \to 3$ | $-1$ | $1$ | $-1/4$ | $-11/20$ | $-5/4$ | $7/20$ |
| 10 | $4 \to 4$ | $0$ | $1$ | $15/4$ | $1/4$ | $-5/4$ | $7/20$ |
| 11 | $5 \to 4$ | $-1$ | $1$ | $15/4$ | $1/4$ | $-25/4$ | $-1/4$ |

---

## 2. Theorem 1 — Exact Unit-Gain Common-Mode Shift Leakage

Let $S \subseteq \{0,\dots,11\}$ be any subset of $|S| = m \ge 5$ lines such that $A_S \in \mathbb{Q}^{m \times 5}$ has full column rank $5$. Consider the noisy observation model
$$
z = A_S \theta + \varepsilon + \delta\,\mathbf{1}_m,
$$
where $\varepsilon \sim \mathcal{N}(0, \sigma^2 I_m)$ is independent per-line centroid noise and $\delta \sim \mathcal{N}(0, a^2)$ is a common-mode additive trap shift independent of $\varepsilon$. Let $\hat{\theta} = A_S^+ z$ be the ordinary least-squares (Moore–Penrose pseudoinverse) estimator, and let $w^T = e_1^T A_S^+$ denote the first row of $A_S^+$.

**Statement.**
1. $w^T \mathbf{1}_m = 1$ identically, and $w^T c = 0$ for all four hyperfine columns $c \in \{c_A^{(e)}, c_B^{(e)}, -c_A^{(g)}, -c_B^{(g)}\}$ restricted to $S$.
2. The error in the recovered hyperfine-free frequency is $\hat{\nu}_0 - \nu_0 = w^T \varepsilon + \delta$. Hence the common-mode shift leaks with **exact unit gain $1$** regardless of which subset $S$ is observed.
3. The exact mean-squared error is
   $$
   \mathrm{RMSE}_{\mathrm{exact}}(\hat{\nu}_0) = \sqrt{\sigma^2 \|w\|_2^2 + a^2} = \sqrt{\sigma_{\mathrm{stat}}^2 + a^2}.
   $$
   In particular, no line-selection strategy or linear inversion of the 12 allowed M1 frequencies alone can suppress a common-mode trap shift $\delta\,\mathbf{1}_m$; external reference calibration or differential variation of trap parameters is strictly necessary.

**Proof.** Because $A_S$ has full column rank $5$, its Moore–Penrose pseudoinverse satisfies $A_S^+ A_S = I_5$. Taking the $(1,1)$ entry yields $e_1^T A_S^+ A_S e_1 = w^T \mathbf{1}_m = 1$, and taking entries $(1, j)$ for $j \in \{2,3,4,5\}$ yields $w^T (A_S)_{:,j} = 0$. Therefore
$$
\hat{\nu}_0 - \nu_0 = w^T(\varepsilon + \delta\mathbf{1}_m) = w^T\varepsilon + \delta(w^T\mathbf{1}_m) = w^T\varepsilon + \delta.
$$
By independence of $\varepsilon$ and $\delta$ and zero means, $\mathbb{E}[(\hat{\nu}_0 - \nu_0)^2] = \sigma^2 \|w\|_2^2 + a^2$. $\blacksquare$

**Exact full 12-line solution.** By exact rational Gaussian elimination of $A^T A$,
$$
\|w_{\mathrm{full}}\|_2^2 = \left((A^T A)^{-1}\right)_{11} = \frac{1910856611}{11922083712} \approx 0.160278744652,
$$
$$
\|w_{\mathrm{full}}\|_2 \approx 0.400348279192.
$$
All 12 rational weights $w_{\mathrm{full},i}$ satisfy $\sum_{i=0}^{11} w_{\mathrm{full},i} = 1$, $\sum_{i=0}^{11} w_{\mathrm{full},i} A_{i,j} = 0$ ($j=2,3,4,5$), and $\sum_{i=0}^{11} w_{\mathrm{full},i}^2 = \frac{1910856611}{11922083712}$ identically.

---

## 3. Theorem 2 — Exact Subset Identifiability and Rank-Deficiency Threshold

Exhaustive exact rational Gaussian elimination over all $\sum_{k=0}^{7} \binom{12}{12-k} = 3,306$ subsets of size $m = 12 - k$ ($k = 0,\dots,7$ dropped lines) yields:

| Dropped $k$ | Kept $m$ | Total $\binom{12}{m}$ | Full rank (5) | Rank-deficient ($<5$) | $\min \|w\|_2$ | $\max \|w\|_2$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 12 | 1 | 1 | 0 | 0.400348 | 0.400348 |
| 1 | 11 | 12 | 12 | 0 | 0.401150 | 0.972275 |
| 2 | 10 | 66 | 66 | 0 | 0.402673 | 1.525434 |
| 3 | 9 | 220 | 220 | 0 | 0.404950 | 4.787804 |
| 4 | 8 | 495 | 495 | 0 | 0.412060 | 6.120306 |
| 5 | 7 | 792 | 792 | 0 | 0.420084 | 23.722240 |
| 6 | 6 | 924 | 914 | 10 | 0.436628 | 38.251866 |
| 7 | 5 | 792 | 718 | 74 | 0.476776 | 139.374638 |

Key consequences:
- **Guaranteed full rank for $k \le 5$ ($m \ge 7$):** Every single one of the $1,586$ subsets retaining at least 7 of the 12 allowed M1 lines uniquely identifies all five parameters $(\nu_0, A_e, B_e, A_g, B_g)$.
- **Exact rank-deficiency threshold at $k = 6$ ($m = 6$):** Exactly $10$ of the $924$ six-line subsets drop below rank 5 (verified by `verify.py`).
- **Geometric precision penalty:** Even while remaining full rank, dropping high-leverage lines severely inflates $\sigma_{\mathrm{stat}}/\sigma = \|w\|_2$: up to $6.120306$ at $k=4$ ($15.3\times$ full-12), $23.722240$ at $k=5$ ($59.3\times$), and $139.374638$ at $k=7$ ($348.1\times$).

---

## 4. Theorem 3 — Full 5,120-Row Audit of the Synthetic Archive

The compressed archive `data/results_0.json.gz`–`data/results_4.json.gz` contains $5 \times 1,024 = 5,120$ synthetic inversion experiments spanning $k \in \{0,1,2,3,4\}$ dropped lines, $\sigma \in [0.1, 100]\text{ Hz}$ (32 log-spaced points), and common-mode shift $a \in [0.01, 100]\text{ Hz}$ (32 log-spaced points), with $N = 2,048$ independent Gaussian draws per sample.

Every single one of the **5,120** records passes independent verification:
- **Zero rank-deficient rows** (consistent with Theorem 2 since $k \le 4 < 6$).
- **Maximum unit-gain residual:** $\max |w^T \mathbf{1} - 1| = 9.326 \times 10^{-14}$.
- **Maximum statistical-uncertainty residual:** $\max |\sigma_{\mathrm{stat}}^{\mathrm{rep}} - \sigma\|w\|_2|/\sigma_{\mathrm{stat}} = 2.418 \times 10^{-14}$.
- **Agreement with Theorem 1 MSE law:** Across all 5,120 samples, the ratio
  $$
  r = \frac{\mathrm{rms\_Hz}}{\sqrt{\sigma_{\mathrm{stat}}^2 + a^2}}
  $$
  has sample mean $0.999669$, sample standard deviation $0.015649$ (matching the exact $\sqrt{\chi^2_{2048}/2048}$ asymptotic standard deviation $1/\sqrt{2N} = 1/\sqrt{4096} = 0.015625$), and range $[0.94588, 1.06460]$.

---

## 5. Explicit Scope Limits (What Is Not Claimed)

- This is a **synthetic linear-inversion and identifiability study** assuming known $J = 5/2$, $I_g = 5/2$, $I_e = 3/2$ and exact first-order Casimir hyperfine formulas.
- No higher-order hyperfine anomalies, magnetic octupole ($C$) terms, second-order hyperfine mixing, Zeeman/electric-quadrupole trap-field tensors, blackbody radiation shifts, or micromotion shifts are modeled.
- **No real experimental detections** are analyzed, and **no experimental determination of the $^{229}\mathrm{Th}^{3+}$ nuclear clock transition frequency** is claimed.

---

## 6. Verified References

1. E. Peik and C. Tamm, *"Nuclear laser spectroscopy of the 3.5 eV transition in Th-229"*, Europhys. Lett. **61**, 181–186 (2003). https://doi.org/10.1209/epl/i2003-00210-x
2. U. C. Perera, H. W. T. Morgan, E. R. Hudson, and A. Derevianko, *"Host-dependent frequency offsets in $^{229}$Th nuclear clockwork"*, Phys. Rev. Lett. (2025). https://arxiv.org/abs/2503.20984
3. D. Moritz, K. Scharl, M. Wiesinger, G. Holthoff, T. Teschler, M. I. Hussain, J. R. Crespo López-Urrutia, T. Dickel, S. Ding, *et al.*, *"A cryogenic Paul trap for probing the nuclear isomeric excited state $^{229\text{m}}\text{Th}^{3+}$"* (2025). https://arxiv.org/abs/2508.01499
4. A. Derevianko, R. T. Elwell, and E. R. Hudson, *"Colloquium: Nuclear clocks"* (2026). https://arxiv.org/abs/2606.11048
5. W. Wang, K. Zhang, K.-M. Xu, J.-B. Hu, and S.-G. Zhou, *"Hyperfine-resolved laser excitation and detection of nuclear isomer in trapped $^{229}\text{Th}^{3+}$ ions"* (2026). https://arxiv.org/abs/2604.27614
