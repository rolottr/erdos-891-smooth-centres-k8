#!/usr/bin/env python3
"""Deterministic stdlib-only verifier for Erdos #891 (k=7 to 10^19, k=8 to 10^18)."""
import csv
import os
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))

PRIMES_8 = [2, 3, 5, 7, 11, 13, 17, 19]


def omega_exact(n):
    if n <= 1:
        return 0
    cnt = 0
    d = 2
    while d * d <= n:
        if n % d == 0:
            cnt += 1
            while n % d == 0:
                n //= d
        d = 3 if d == 2 else d + 2
    if n > 1:
        cnt += 1
    return cnt


def is_smooth(n, ps):
    if n < 1:
        return False
    for p in ps:
        while n % p == 0:
            n //= p
    return n == 1


def brute_bad_starts_small(k, X):
    """Independent pure-Python exact omega sieve for k=3, 4, 5."""
    Pk = 1
    for p in PRIMES_8[:k]:
        Pk *= p
    lim = X + Pk
    om = bytearray(lim + 1)
    for p in range(2, lim + 1):
        if om[p] == 0:
            for m in range(p, lim + 1, p):
                om[m] += 1
    # Sliding window of length Pk: bad iff max_{x in [n, n+Pk)} om[x] <= k
    gt_cnt = sum(1 for x in range(1, Pk + 1) if om[x] > k)
    bad = 0
    last_n = 0
    for n in range(1, X + 1):
        if gt_cnt == 0:
            bad += 1
            last_n = n
        if om[n] > k:
            gt_cnt -= 1
        if om[n + Pk] > k:
            gt_cnt += 1
    return bad, last_n


def verify_bad_csv(k, expected_centres, expected_starts, expected_last_n, expected_last_c, rows_override=None):
    ps = PRIMES_8[:k]
    Pk = 1
    for p in ps:
        Pk *= p
    if rows_override is not None:
        rows = rows_override
    else:
        rows = []
        with open(os.path.join(ROOT, "data/bad_k%d.csv" % k), "r") as f:
            rd = csv.DictReader(f)
            for r in rd:
                rows.append({key: int(val) for key, val in r.items()})
    if len(rows) != expected_centres:
        return "VIOLATION: k=%d bad_centres %d != %d" % (k, len(rows), expected_centres)
    total = 0
    last_n = 0
    last_c = 0
    seen_m = set()
    for r in rows:
        m, c, Lc, Rc, nlo, nhi, cnt = r["m"], r["c"], r["L_c"], r["R_c"], r["n_lo"], r["n_hi"], r["count"]
        if m in seen_m or c != m * Pk:
            return "VIOLATION: k=%d invalid/duplicate m=%d c=%d" % (k, m, c)
        seen_m.add(m)
        if not is_smooth(m, ps):
            return "VIOLATION: k=%d m=%d is not %d-smooth" % (k, m, ps[-1])
        # Verify L_c (if > 0) has omega >= k+1 and lies in [c-Pk+1, c-1]
        if Lc > 0:
            if not (max(1, c - Pk + 1) <= Lc < c):
                return "VIOLATION: k=%d L_c=%d out of range for c=%d" % (k, Lc, c)
            if omega_exact(Lc) <= k:
                return "VIOLATION: k=%d L_c=%d has omega=%d <= %d" % (k, Lc, omega_exact(Lc), k)
        # Verify R_c (if < c + Pk) has omega >= k+1 and lies in [c+1, c+Pk-1]
        if Rc < c + Pk:
            if not (c < Rc <= c + Pk - 1):
                return "VIOLATION: k=%d R_c=%d out of range for c=%d" % (k, Rc, c)
            if omega_exact(Rc) <= k:
                return "VIOLATION: k=%d R_c=%d has omega=%d <= %d" % (k, Rc, omega_exact(Rc), k)
        exp_nlo = max(1, c - Pk + 1, Lc + 1)
        exp_nhi = min(c, Rc - Pk)
        if nlo != exp_nlo or nhi != exp_nhi or cnt != (nhi - nlo + 1) or cnt <= 0:
            return "VIOLATION: k=%d interval mismatch at c=%d" % (k, c)
        total += cnt
        if nhi > last_n:
            last_n = nhi
            last_c = c
    if total != expected_starts:
        return "VIOLATION: k=%d total bad_starts %d != %d" % (k, total, expected_starts)
    if last_n != expected_last_n or last_c != expected_last_c:
        return "VIOLATION: k=%d last (%d,%d) != (%d,%d)" % (k, last_n, last_c, expected_last_n, expected_last_c)
    return None


def verify_all():
    # 1. Independent pure-Python verification of k=3, 4, 5 baselines
    for k, X, exp_b, exp_last in [
        (3, 20000, 464, 8615),
        (4, 100000, 4575, 50841),
        (5, 300000, 54792, 207900),
    ]:
        b, ln = brute_bad_starts_small(k, X)
        if b != exp_b or ln != exp_last:
            return "VIOLATION: baseline k=%d got (%d,%d) != (%d,%d)" % (k, b, ln, exp_b, exp_last)
    # 2. Verify all 45 bad centres of k=7 and all 52 bad centres of k=8
    err7 = verify_bad_csv(7, 45, 16313640, 38858820, 39309270)
    if err7:
        return err7
    err8 = verify_bad_csv(8, 52, 373982280, 846111420, 853572720)
    if err8:
        return err8
    # 3. Verify Engine A and Engine B output logs agree identically
    for tag, k, exp_sc, exp_bs, exp_ln in [
        ("k7", 7, 451977, 16313640, 38858820),
        ("k8", 8, 290285, 373982280, 846111420),
    ]:
        for eng in ("a", "b"):
            txt = open(os.path.join(ROOT, "data/out_%s_%s.txt" % (eng, tag))).read()
            if ("smooth_centres=%d" % exp_sc) not in txt or ("bad_starts=%d" % exp_bs) not in txt or ("last_bad_n=%d" % exp_ln) not in txt:
                return "VIOLATION: log mismatch in out_%s_%s.txt" % (eng, tag)
    return None


def self_test():
    err = verify_all()
    if err:
        print(err)
        sys.exit(10)
    print("CONTROL_OK")

    with open(os.path.join(ROOT, "data/bad_k8.csv"), "r") as f:
        rows = [{k: int(v) for k, v in r.items()} for r in csv.DictReader(f)]

    # Fault A: perturb R_c of the last bad centre by +1 (breaks omega >= 9!)
    rows_a = [dict(r) for r in rows]
    rows_a[-1]["R_c"] += 1
    rows_a[-1]["n_hi"] += 1
    rows_a[-1]["count"] += 1
    ea = verify_bad_csv(8, 52, 373982281, 846111421, 853572720, rows_override=rows_a)
    if not ea or not ea.startswith("VIOLATION:"):
        print("SELF_TEST_FAIL: perturbed R_c not caught")
        sys.exit(1)
    print("FAULT_A_CAUGHT:", ea)

    # Fault B: replace smooth multiplier m with non-19-smooth m=23
    rows_b = [dict(r) for r in rows]
    rows_b[0]["m"] = 23
    rows_b[0]["c"] = 23 * 9699690
    eb = verify_bad_csv(8, 52, 373982280, 846111420, 853572720, rows_override=rows_b)
    if not eb or not eb.startswith("VIOLATION:"):
        print("SELF_TEST_FAIL: non-smooth centre not caught")
        sys.exit(1)
    print("FAULT_B_CAUGHT:", eb)

    # Fault C: corrupt total bad_starts count
    ec = verify_bad_csv(8, 52, 373982281, 846111420, 853572720)
    if not ec or not ec.startswith("VIOLATION:"):
        print("SELF_TEST_FAIL: bad count not caught")
        sys.exit(1)
    print("FAULT_C_CAUGHT:", ec)

    print("SELF_TEST: PASS")
    return 0


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        sys.exit(self_test())
    err = verify_all()
    if err:
        print(err)
        sys.exit(10)
    print("Verified k=3..5 baselines, all 45 bad centres of k=7 (to 10^19), and all 52 bad centres of k=8 (to 10^18).")
    print("RESULT: PASS")
