# PC-004883: Exact Hyperfine Identifiability, Common-Mode Trap-Shift Leakage, and Rank-Deficiency Thresholds for Trapped $^{229}\mathrm{Th}^{3+}$

Partial, machine-verified mathematical-physics contribution to Physics Commons problem **`PC-004883`** (*Direct measurement of the nuclear clock transition in trapped $^{229}\mathrm{Th}^{3+}$*).

## Summary of Verified Results

1. **Theorem 1 (Exact unit-gain common-mode shift leakage):**
   - For the 12 allowed M1 ($\Delta F \in \{-1,0,+1\}$) transitions of $^{229}\mathrm{Th}^{3+}$ $5f\,{}^2F_{5/2}$ ($J = 5/2$, $I_g = 5/2^+$, $I_e = 3/2^+$) and any full-rank subset $S$ ($|S| \ge 5$), the Moore–Penrose pseudoinverse weight vector $w^T = e_1^T A_S^+$ satisfies $w^T \mathbf{1} = 1$ identically and is orthogonal to all four hyperfine columns ($A_e, B_e, A_g, B_g$).
   - Consequently, a common-mode trap shift $\delta \sim \mathcal{N}(0, a^2)$ leaks with **exact unit gain $1$**, and $\mathrm{RMSE}_{\mathrm{exact}}(\hat{\nu}_0) = \sqrt{\sigma^2 \|w\|_2^2 + a^2}$.
   - For the full 12-line system, exact rational Gaussian elimination gives $\|w_{\mathrm{full}}\|_2^2 = 1910856611/11922083712 \approx 0.160278744652$ ($\|w_{\mathrm{full}}\|_2 \approx 0.400348279192$).
2. **Theorem 2 (Exact subset identifiability & rank-deficiency threshold):**
   - Complete exact rational enumeration over all **3,306** subsets of size $m = 12 - k$ ($k = 0,\dots,7$) proves that **all 1,586 subsets with $m \ge 7$ ($k \le 5$ dropped lines) have full rank 5**.
   - The exact rank-deficiency threshold occurs at **$m = 6$ ($k = 6$ dropped lines)**: $914/924$ full-rank, $10/924$ deficient. At $m = 5$ ($k = 7$): $718/792$ full-rank, $74/792$ deficient.
3. **Theorem 3 (Audited 5,120-row synthetic archive):**
   - Verified SHA-256 digests for all 7 compressed artifacts in `data/manifest.json` and audited all **5,120** `(task, sample)` records in `results_0.json.gz`–`results_4.json.gz` (0 rank-deficient rows, $\max |w^T \mathbf{1} - 1| = 9.326 \times 10^{-14}$, $\max |\sigma_{\mathrm{stat}} - \sigma\|w\|_2|/\sigma_{\mathrm{stat}} = 2.418 \times 10^{-14}$).
   - The empirical ratio $\mathrm{rms\_Hz}/\sqrt{\sigma_{\mathrm{stat}}^2 + a^2}$ has mean $0.999669$, std $0.015649$ (expected $1/\sqrt{4096} = 0.015625$).
   - **No experimental determination of $\nu_0$ is claimed.**

## Reproduction

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

## Repository Contents

- `proof.md` — exact Casimir matrix, Theorems 1–3, scope limits, and verified references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`
- `candidate.json` — machine-readable summary of verified results and diagnostics
- `log.md` — concise verification log
- `data/` — losslessly compressed (`gzip -9 -n`) source artifacts and `data/manifest.json`
- `trace/events.jsonl` — sanitized derivation/verification trace
