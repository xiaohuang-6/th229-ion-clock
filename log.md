# Verification Log — PC-004883

- Compressed 7 source artifacts (`problem.json`, `solve.py`, `results_0.json`–`results_4.json`) into `data/` with deterministic `gzip -9 -n` (`mtime=0`) and recorded SHA-256 digests in `data/manifest.json`.
- Omitted internal batch-scheduler scripts, stdout/stderr logs, and status files.
- Verified all 5 literature references against web search results (Peik & Tamm 2003; Perera et al. 2025, arXiv:2503.20984; Moritz et al. 2025, arXiv:2508.01499; Derevianko et al. 2026, arXiv:2606.11048; Wang et al. 2026, arXiv:2604.27614).
- Derived and verified in exact Python `fractions.Fraction` arithmetic:
  - Hyperfine weighted-centroid sum rules for $I_g = 5/2$ and $I_e = 3/2$ ($J = 5/2$).
  - Theorem 1: exact unit-gain common-mode leakage ($w^T \mathbf{1} = 1$, $w^T c = 0$, $\|w_{\mathrm{full}}\|_2^2 = 1910856611/11922083712 \approx 0.160278744652$).
  - Theorem 2: exhaustive rank enumeration across all 3,306 subsets ($k = 0,\dots,7$); exact full rank for all $m \ge 7$ and first rank deficiency at $m = 6$ ($10/924$ deficient).
  - Theorem 3: full audit of all 5,120 rows in `results_0.json.gz`–`results_4.json.gz` against $\sqrt{\sigma_{\mathrm{stat}}^2 + a^2}$.
- Built pure-stdlib verifier `verify.py` with 12/12 fail-closed tamper tests and verified byte-identical output across two consecutive runs of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`.
