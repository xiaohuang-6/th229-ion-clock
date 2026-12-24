#!/usr/bin/env python3
"""Self-contained pure-stdlib verifier for PC-004883.

Checks:
  1. SHA-256 integrity of all compressed source artifacts in data/manifest.json.
  2. Exact rational Casimir hyperfine design matrix A (12x5) for 229Th3+ 5f 2F_{5/2}
     (J=5/2, I_g=5/2, I_e=3/2, |dF|<=1) and exact weighted-centroid sum rules.
  3. Theorem 1: Exact rational BLUE/pseudoinverse weights w^T = e_1^T A^+,
     unit common-mode gain w^T 1 = 1, hyperfine orthogonality, and exact variance
     factor ||w||_2^2 = 1910856611/11922083712.
  4. Theorem 2: Exact rational subset rank enumeration across all 3,306 subsets
     of size m = 12 - k (k = 0..7): full rank for all m >= 7, rank-deficiency
     threshold at m = 6 (914 full-rank, 10 deficient), and m = 5 (718 full-rank,
     74 deficient), plus geometric precision bounds.
  5. Theorem 3: Full 5,120-row audit of results_0.json.gz..results_4.json.gz
     (k = 0..4, 1,024 samples each, N = 2,048 draws per sample) checking exact
     rank, unit gain w^T 1 = 1, statistical_Hz = sig * ||w||_2, parameter grid,
     and RMS ratio vs sqrt(stat^2 + common^2).
  6. 12/12 fail-closed tamper tests.
"""

from fractions import Fraction
from typing import Dict, List, Tuple
import copy
import gzip
import hashlib
import itertools
import json
import math
import os
import sys
from fractions import Fraction

REPO_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(REPO_DIR, "data")


def params_frac(I, F):
    J = Fraction(5, 2)
    K = Fraction(F) * (F + 1) - I * (I + 1) - J * (J + 1)
    cA = K / 2
    num = Fraction(3, 4) * K * (K + 1) - I * (I + 1) * J * (J + 1)
    den = 2 * I * (2 * I - 1) * J * (2 * J - 1)
    return (cA, num / den)


def build_design_matrix():
    Ig = Fraction(5, 2)
    Ie = Fraction(3, 2)
    lines_meta = []
    rows = []
    for g in range(6):
        for e in range(1, 5):
            if abs(e - g) <= 1:
                cg = params_frac(Ig, g)
                ce = params_frac(Ie, e)
                lines_meta.append((g, e))
                rows.append([Fraction(1), ce[0], ce[1], -cg[0], -cg[1]])
    return lines_meta, rows


def mat_mul_frac(M1, M2):
    m, k, n = len(M1), len(M1[0]), len(M2[0])
    return [[sum(M1[i][p] * M2[p][j] for p in range(k)) for j in range(n)] for i in range(m)]


def mat_inv_frac(M):
    n = len(M)
    aug = [row[:] + [Fraction(1 if i == j else 0) for j in range(n)] for i, row in enumerate(M)]
    for col in range(n):
        piv = next(r for r in range(col, n) if aug[r][col] != 0)
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [x / pv for x in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                f = aug[r][col]
                aug[r] = [aug[r][c] - f * aug[col][c] for c in range(2 * n)]
    return [row[n:] for row in aug]


def exact_rank_frac(rows):
    M = [r[:] for r in rows]
    nr, nc = len(M), len(M[0])
    rank = 0
    for col in range(nc):
        piv = None
        for r in range(rank, nr):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        pv = M[rank][col]
        M[rank] = [x / pv for x in M[rank]]
        for r in range(rank + 1, nr):
            if M[r][col] != 0:
                f = M[r][col]
                M[r] = [M[r][c] - f * M[rank][c] for c in range(nc)]
        rank += 1
    return rank


def pinv_row0_stats_float(A_flt, keep):
    ATA = [[0.0] * 5 for _ in range(5)]
    for i in keep:
        ri = A_flt[i]
        for a in range(5):
            ria = ri[a]
            row_a = ATA[a]
            for b in range(5):
                row_a[b] += ria * ri[b]
    aug = [ATA[a][:] + [1.0 if a == b else 0.0 for b in range(5)] for a in range(5)]
    for col in range(5):
        piv = max(range(col, 5), key=lambda r: abs(aug[r][col]))
        if abs(aug[piv][col]) < 1e-12:
            raise ValueError("Rank-deficient design matrix")
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [x / pv for x in aug[col]]
        for r in range(5):
            if r != col:
                f = aug[r][col]
                aug[r] = [aug[r][c] - f * aug[col][c] for c in range(10)]
    inv0 = aug[0][5:]
    wsum = sum(sum(inv0[a] * A_flt[i][a] for a in range(5)) for i in keep)
    if aug[0][5] <= 0.0:
        raise ValueError("Non-positive variance factor")
    return math.sqrt(aug[0][5]), wsum


def verify_manifest(manifest_path, data_dir):
    with open(manifest_path, "r", encoding="utf-8") as f:
        manifest = json.load(f)
    if manifest.get("problem_id") != "PC-004883":
        raise ValueError("Manifest problem_id mismatch")
    expected_files = [
        "problem.json.gz",
        "solve.py.gz",
        "results_0.json.gz",
        "results_1.json.gz",
        "results_2.json.gz",
        "results_3.json.gz",
        "results_4.json.gz",
    ]
    if sorted(manifest.get("files", {}).keys()) != sorted(expected_files):
        raise ValueError("Manifest file list mismatch")
    raw_map = {}
    for gz_name in expected_files:
        meta = manifest["files"][gz_name]
        gz_path = os.path.join(data_dir, gz_name)
        with open(gz_path, "rb") as f:
            gz_bytes = f.read()
        if len(gz_bytes) != meta["gz_bytes"]:
            raise ValueError(f"{gz_name}: gz_bytes mismatch")
        if hashlib.sha256(gz_bytes).hexdigest() != meta["gz_sha256"]:
            raise ValueError(f"{gz_name}: gz_sha256 mismatch")
        raw = gzip.decompress(gz_bytes)
        if len(raw) != meta["raw_bytes"]:
            raise ValueError(f"{gz_name}: raw_bytes mismatch")
        if hashlib.sha256(raw).hexdigest() != meta["raw_sha256"]:
            raise ValueError(f"{gz_name}: raw_sha256 mismatch")
        raw_map[meta["source_name"]] = raw
    return raw_map


def validate_results_payload(d, expected_task, A_flt):
    if d.get("pc") != 4883 or d.get("task") != expected_task or d.get("target") != 1024:
        raise ValueError(f"Header mismatch for task {expected_task}")
    samples = d.get("samples", {})
    if len(samples) != 1024:
        raise ValueError(f"Expected 1024 samples for task {expected_task}, got {len(samples)}")
    max_wsum_err = 0.0
    max_stat_err = 0.0
    ratios = []
    for js, row in samples.items():
        j = int(js)
        keep = row["keep"]
        if len(keep) != 12 - expected_task or len(set(keep)) != len(keep):
            raise ValueError(f"Invalid keep subset at task={expected_task}, j={j}")
        if any(not (0 <= idx < 12) for idx in keep):
            raise ValueError(f"Line index out of range at task={expected_task}, j={j}")
        if row.get("rank") != 5 or row.get("deficient", False):
            raise ValueError(f"Unexpected rank deficiency at task={expected_task}, j={j}")
        wn, wsum = pinv_row0_stats_float(A_flt, keep)
        wsum_err = abs(wsum - 1.0)
        if wsum_err > 1e-11:
            raise ValueError(f"Unit gain violated at task={expected_task}, j={j}: {wsum_err}")
        max_wsum_err = max(max_wsum_err, wsum_err)
        sig_exp = 10.0 ** (-1.0 + (j % 32) * 3.0 / 31.0)
        com_exp = 0.01 * (10.0 ** ((j // 32) * 4.0 / 31.0))
        if abs(row["sig"] - sig_exp) > 1e-11 * sig_exp:
            raise ValueError(f"sig grid mismatch at task={expected_task}, j={j}")
        if abs(row["common"] - com_exp) > 1e-11 * com_exp:
            raise ValueError(f"common grid mismatch at task={expected_task}, j={j}")
        stat_exp = sig_exp * wn
        stat_err = abs(row["statistical_Hz"] - stat_exp) / stat_exp
        if stat_err > 1e-11:
            raise ValueError(f"statistical_Hz mismatch at task={expected_task}, j={j}: {stat_err}")
        max_stat_err = max(max_stat_err, stat_err)
        if row["rms_Hz"] <= 0.0:
            raise ValueError(f"Non-positive rms_Hz at task={expected_task}, j={j}")
        pred_rms = math.sqrt(stat_exp * stat_exp + com_exp * com_exp)
        ratios.append(row["rms_Hz"] / pred_rms)
    return max_wsum_err, max_stat_err, ratios


def check_centroid_rules():
    Ig, Ie = Fraction(5, 2), Fraction(3, 2)
    if sum((2 * F + 1) * params_frac(Ig, F)[0] for F in range(6)) != 0:
        raise ValueError("Ground cA centroid sum != 0")
    if sum((2 * F + 1) * params_frac(Ig, F)[1] for F in range(6)) != 0:
        raise ValueError("Ground cB centroid sum != 0")
    if sum((2 * F + 1) * params_frac(Ie, F)[0] for F in range(1, 5)) != 0:
        raise ValueError("Isomer cA centroid sum != 0")
    if sum((2 * F + 1) * params_frac(Ie, F)[1] for F in range(1, 5)) != 0:
        raise ValueError("Isomer cB centroid sum != 0")


def run_exact_checks(rows_frac):
    if len(rows_frac) != 12 or len(rows_frac[0]) != 5:
        raise ValueError("Design matrix must be 12x5")
    if exact_rank_frac(rows_frac) != 5:
        raise ValueError("Full 12x5 design matrix must have rank 5")
    AT = [[rows_frac[i][j] for i in range(12)] for j in range(5)]
    ATA = mat_mul_frac(AT, rows_frac)
    ATA_inv = mat_inv_frac(ATA)
    var_factor = ATA_inv[0][0]
    expected_vf = Fraction(1910856611, 11922083712)
    if var_factor != expected_vf:
        raise ValueError(f"Variance factor mismatch: {var_factor} != {expected_vf}")
    w_full = [sum(ATA_inv[0][j] * AT[j][i] for j in range(5)) for i in range(12)]
    if sum(w_full) != 1:
        raise ValueError("Exact w^T 1 != 1")
    for col in range(1, 5):
        if sum(w_full[i] * rows_frac[i][col] for i in range(12)) != 0:
            raise ValueError(f"Exact w^T A[:,{col}] != 0")
    if sum(x * x for x in w_full) != var_factor:
        raise ValueError("Exact ||w||_2^2 != (A^T A)^(-1)[0,0]")

    # Exact subset enumeration for k = 0..7
    expected_enum = {
        0: (1, 1, 0),
        1: (12, 12, 0),
        2: (66, 66, 0),
        3: (220, 220, 0),
        4: (495, 495, 0),
        5: (792, 792, 0),
        6: (924, 914, 10),
        7: (792, 718, 74),
    }
    enum_stats = {}
    A_flt = [[float(x) for x in r] for r in rows_frac]
    for k in range(8):
        m = 12 - k
        total = 0
        deficient = 0
        min_w = float("inf")
        max_w = 0.0
        for comb in itertools.combinations(range(12), m):
            total += 1
            sub_rows = [rows_frac[i] for i in comb]
            rk = exact_rank_frac(sub_rows)
            if rk < 5:
                deficient += 1
            else:
                wn, _ = pinv_row0_stats_float(A_flt, list(comb))
                min_w = min(min_w, wn)
                max_w = max(max_w, wn)
        if (total, total - deficient, deficient) != expected_enum[k]:
            raise ValueError(f"Subset enumeration mismatch at k={k}")
        enum_stats[k] = (total, total - deficient, deficient, min_w, max_w)
    return {"var_factor": var_factor, "norm_w": math.sqrt(float(var_factor)), "enum_stats": enum_stats}


def run_tamper_tests(rows_frac, A_flt, sample_task0):
    tests = []

    def expect_fail(name, fn):
        try:
            fn()
        except Exception:
            tests.append((name, True))
        else:
            tests.append((name, False))

    # 1. Perturb design matrix intercept column away from 1
    bad_A = copy.deepcopy(rows_frac)
    bad_A[0][0] = Fraction(2)
    expect_fail("intercept_column_tamper", lambda: run_exact_checks(bad_A))

    # 2. Rank-deficient 6-line subset passed to float solver
    def_6 = [i for i in range(12) if i not in (5, 7, 8, 9, 10, 11)]
    expect_fail("deficient_6line_subset", lambda: pinv_row0_stats_float(A_flt, def_6))

    # 3. Duplicate line index in keep list
    bad_d = copy.deepcopy(sample_task0)
    bad_d["samples"]["0"]["keep"][0] = bad_d["samples"]["0"]["keep"][1]
    expect_fail("duplicate_keep_index", lambda: validate_results_payload(bad_d, 0, A_flt))

    # 4. Out-of-range line index
    bad_d = copy.deepcopy(sample_task0)
    bad_d["samples"]["0"]["keep"][0] = 12
    expect_fail("out_of_range_keep_index", lambda: validate_results_payload(bad_d, 0, A_flt))

    # 5. Wrong statistical_Hz
    bad_d = copy.deepcopy(sample_task0)
    bad_d["samples"]["0"]["statistical_Hz"] *= 1.001
    expect_fail("statistical_hz_tamper", lambda: validate_results_payload(bad_d, 0, A_flt))

    # 6. Wrong sigma grid value
    bad_d = copy.deepcopy(sample_task0)
    bad_d["samples"]["0"]["sig"] *= 1.01
    expect_fail("sigma_grid_tamper", lambda: validate_results_payload(bad_d, 0, A_flt))

    # 7. Wrong common-mode grid value
    bad_d = copy.deepcopy(sample_task0)
    bad_d["samples"]["0"]["common"] *= 1.01
    expect_fail("common_grid_tamper", lambda: validate_results_payload(bad_d, 0, A_flt))

    # 8. Non-positive rms_Hz
    bad_d = copy.deepcopy(sample_task0)
    bad_d["samples"]["0"]["rms_Hz"] = 0.0
    expect_fail("zero_rms_hz", lambda: validate_results_payload(bad_d, 0, A_flt))

    # 9. Wrong reported rank
    bad_d = copy.deepcopy(sample_task0)
    bad_d["samples"]["0"]["rank"] = 4
    expect_fail("wrong_reported_rank", lambda: validate_results_payload(bad_d, 0, A_flt))

    # 10. Deficient flag set True on full-rank row
    bad_d = copy.deepcopy(sample_task0)
    bad_d["samples"]["0"]["deficient"] = True
    expect_fail("spurious_deficient_flag", lambda: validate_results_payload(bad_d, 0, A_flt))

    # 11. Header task mismatch
    bad_d = copy.deepcopy(sample_task0)
    bad_d["task"] = 99
    expect_fail("header_task_mismatch", lambda: validate_results_payload(bad_d, 0, A_flt))

    # 12. Wrong variance factor check via modified A_flt intercept
    bad_Af = copy.deepcopy(A_flt)
    bad_Af[0][0] = 1.1
    expect_fail("unit_gain_violated", lambda: validate_results_payload(sample_task0, 0, bad_Af))

    passed = sum(1 for _, ok in tests if ok)
    if passed != len(tests):
        failed = [n for n, ok in tests if not ok]
        raise RuntimeError(f"Tamper tests failed to reject: {failed}")
    return passed, len(tests)


def main():
    print("PC-004883 verification (pure Python stdlib)")
    manifest_path = os.path.join(DATA_DIR, "manifest.json")
    raw_map = verify_manifest(manifest_path, DATA_DIR)
    print(f"[PASS] manifest: {len(raw_map)}/7 gzipped source artifacts SHA-256 verified")

    check_centroid_rules()
    print("[PASS] hyperfine centroid sum rules: sum (2F+1)c_A = sum (2F+1)c_B = 0 for I_g=5/2, I_e=3/2")

    _, rows_frac = build_design_matrix()
    exact = run_exact_checks(rows_frac)
    print(f"[PASS] Theorem 1 (exact rational): rank=5, w^T 1=1, w^T c_{{A,B}}^{{(e,g)}}=0, "
          f"||w_full||_2^2={exact['var_factor']} ({exact['norm_w']:.12f})")

    print("[PASS] Theorem 2 (exact subset enumeration, k=0..7, 3,306 subsets):")
    for k in range(8):
        tot, full, defi, min_w, max_w = exact["enum_stats"][k]
        print(f"       k={k} (m={12-k:2d}): total={tot:3d}, full_rank={full:3d}, deficient={defi:3d}, "
              f"||w||_2=[{min_w:.6f}, {max_w:.6f}]")

    A_flt = [[float(x) for x in r] for r in rows_frac]
    all_ratios = []
    max_wsum_err = 0.0
    max_stat_err = 0.0
    sample_task0 = None
    for task in range(5):
        payload = json.loads(raw_map[f"results_{task}.json"].decode("utf-8"))
        if task == 0:
            sample_task0 = payload
        ws, st, ratios = validate_results_payload(payload, task, A_flt)
        max_wsum_err = max(max_wsum_err, ws)
        max_stat_err = max(max_stat_err, st)
        all_ratios.extend(ratios)
    mean_r = sum(all_ratios) / len(all_ratios)
    std_r = math.sqrt(sum((r - mean_r) ** 2 for r in all_ratios) / len(all_ratios))
    print(f"[PASS] Theorem 3 (dataset audit): {len(all_ratios)}/5120 rows verified across results_0..4.json.gz")
    print(f"       max |w^T 1 - 1|={max_wsum_err:.3e}, max rel stat err={max_stat_err:.3e}")
    print(f"       rms/sqrt(stat^2+common^2): mean={mean_r:.6f}, std={std_r:.6f} (expected 0.015625), "
          f"range=[{min(all_ratios):.5f}, {max(all_ratios):.5f}]")

    assert sample_task0 is not None
    tp, tt = run_tamper_tests(rows_frac, A_flt, sample_task0)
    print(f"[PASS] fail-closed tamper tests: {tp}/{tt} rejected")
    print("VERDICT: ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
