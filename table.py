#!/usr/bin/env python3
"""Erdos #1029 ($100): exact finite-k symmetric lopsided local-lemma
(split-event) Ramsey lower bound, k=3..3200.

Events: one per colour c and k-set S, A(S,c) = "S is monochromatic in
colour c", p = 2^(-m), m = C(k,2), fair random colouring.
Lopsidependency graph: join A(S,c) to A(T,1-c) iff |S cap T| >= 2.
Degree D(k,n) = #{T : |T cap S| >= 2}
             = C(n,k) - C(n-k,k) - k*C(n-k,k-1)
             = sum_{j>=2} C(k,j) C(n-k,k-j).
The lopsidependency inequality Pr(A | no non-neighbour occurs) <= p is
proved in README.md (condition on edges outside S; the admissible
colourings of the edges inside S form a downward-closed family, so if
the all-c colouring is admissible the family is everything).
Symmetric lopsided LLL (Erdos-Spencer 1991): if
    p <= D^D/(D+1)^(D+1),  i.e.  ln(D+1) + D ln(1+1/D) <= m ln 2,
then some colouring of K_n has no monochromatic K_k, so R(k) > n.
B_lop(k) = n_max + 1 with n_max the largest n satisfying the inequality.
The classical merged-event symmetric LLL column (own earlier tables,
k<=200 EPAD gqj5wm VERIFIED; k=201..1600 computed 27 Dec 2026) is
recomputed alongside for comparison: same D-1 dependency degree,
target (m-1) ln 2.

Exactness.
 k<=200: candidate from the expansion below, then adjusted and certified
   with exact integer D (math.comb) and Decimal (100 digits) evaluation
   of ln(D+1)+D ln(1+1/D) via the alternating-series bracket
   1-1/(2D) < D ln(1+1/D) < 1-1/(2D)+1/(3D^2).
 k>200: mpmath at dps = 0.16k+120 digits.  ln D is evaluated as
   ln T2 + log1p(r3), T2 = C(k,2)C(n-k,k-2), r3 = T3/T2 exact ratio,
   with ln C(N,K) by the expansion
     K ln N - ln(K!) - K(K-1)/(2N) - (K-1)K(2K-1)/(12N^2) - R,
     0 < R < K^4/(12 N^3 (1-K/N)).
   Omitted terms: R (above), the j>=4 part of D (relative size
   <= r3 * k^2/(4(n-2k)) / (1-k^2/(4(n-2k)))), and
   1 - D ln(1+1/D) - 1/(2D) in [0, 1/(3D^2)] plus ln(1+1/D) <= 1/D,
   i.e. using f(n)=ln D+1 in place of ln(D+1)+D ln(1+1/D) errs by
   < 1/D.  All are asserted < margin/1000 for every row, where margin
   is the recorded distance of f from the target; dps is chosen so
   rounding (~10^(6-dps) absolute, values <= ~3.6e6) is likewise
   negligible against the margins (asserted > 10^-(dps-90)).

Usage: table.py KMIN KMAX OUTFILE
"""
import csv, sys
from decimal import Decimal, getcontext
from math import comb
import mpmath as mp

def set_dps(k):
    mp.mp.dps = int(0.16 * k) + 120

def logD(k, n, lg):
    """ln D(k,n) by expansion; lg = loggamma(k-1) = ln((k-2)!)."""
    N, K = n - k, k - 2
    logC = (K * mp.log(mp.mpf(N)) - lg
            - mp.mpf(K * (K - 1)) / (2 * N)
            - mp.mpf((K - 1) * K * (2 * K - 1)) / (12 * mp.mpf(N) ** 2))
    r3 = mp.mpf(k - 2) / 3 * mp.mpf(k - 2) / (n - 2 * k + 3)
    return mp.log(mp.mpf(k * (k - 1) // 2)) + logC + mp.log1p(r3), r3

def solve(k, target, lg):
    """Largest n with logD(k,n)+1 <= target (increasing in n)."""
    n = mp.mpf(k) * mp.mpf(2) ** (mp.mpf(k) / 2) * mp.mpf('0.45')
    for _ in range(60):
        ni = int(mp.floor(n))
        f, _ = logD(k, ni, lg)
        step = (target - (f + 1)) * mp.mpf(ni) / (k - 2)
        n = mp.mpf(ni) + step
        if abs(step) < mp.mpf('0.001'):
            break
    lo = int(mp.floor(n))
    while logD(k, lo, lg)[0] + 1 > target:
        lo -= 1
    while logD(k, lo + 1, lg)[0] + 1 <= target:
        lo += 1
    return lo

def exact_cond(k, n, merged):
    """Decimal value of ln(d+1)+d ln(1+1/d) - target, d = D or D-1.
    Returns (midpoint, half_width) with the series bracket."""
    getcontext().prec = 100
    D = comb(n, k) - comb(n - k, k) - k * comb(n - k, k - 1) if n >= 2 * k \
        else sum(comb(k, j) * comb(n - k, k - j)
                 for j in range(2, k + 1) if 0 <= k - j <= n - k)
    d = D - 1 if merged else D
    m = k * (k - 1) // 2
    target = Decimal(m - 1 if merged else m) * Decimal(2).ln()
    if d <= 0:
        return Decimal(-1), Decimal(0)
    dd = Decimal(d)
    series_mid = 1 - 1 / (2 * dd) + 1 / (6 * dd * dd)
    half = 1 / (6 * dd * dd)
    return Decimal(d + 1).ln() + series_mid - target, half

def row(k):
    set_dps(k)
    lg = mp.loggamma(k - 1)
    m = k * (k - 1) // 2
    ln2 = mp.log(2)
    out = {"k": k}
    for name, target, merged in (("lopsided", m * ln2, False),
                                 ("classical", (m - 1) * ln2, True)):
        if k < 10:
            lo = k
            while exact_cond(k, lo + 1, merged)[0] <= 0:
                lo += 1
        else:
            lo = solve(k, target, lg)
        if k <= 200:
            # exact adjustment + certification
            while True:
                v, h = exact_cond(k, lo + 1, merged)
                if v + h <= 0:
                    lo += 1
                else:
                    break
            while True:
                v, h = exact_cond(k, lo, merged)
                if v - h > 0:
                    lo -= 1
                else:
                    break
            v, h = exact_cond(k, lo, merged)
            vf, hf = exact_cond(k, lo + 1, merged)
            assert v + h <= 0 and vf - hf > 0, (k, name)
            margin, fail = mp.mpf(str(-v)), mp.mpf(str(vf))
        else:
            f_lo, r3 = logD(k, lo, lg)
            f_hi, _ = logD(k, lo + 1, lg)
            margin = target - (f_lo + 1)
            fail = (f_hi + 1) - target
            assert margin > 0 and fail > 0, (k, name)
            # rigorous error bound for f = ln D + 1
            N, K = lo - k, k - 2
            err = (mp.mpf(K) ** 4 / (12 * mp.mpf(N) ** 3 * (1 - mp.mpf(K) / N))
                   + r3 * mp.mpf(k) ** 2 / (4 * (lo - 2 * k))
                   + mp.e ** (-f_lo))
            assert err < min(margin, fail) / 1000, (k, name, err, margin, fail)
            assert min(margin, fail) > mp.mpf(10) ** (-(mp.mp.dps - 90)), (k, name)
        denom = k * mp.mpf(2) ** (mp.mpf(k) / 2)
        out[name + "_Rge"] = lo + 1
        out[name + "_ratio"] = mp.nstr((lo + 1) / denom, 12)
        out[name + "_margin"] = mp.nstr(margin, 4)
        out[name + "_fail_margin"] = mp.nstr(fail, 4)
    out["gain_ratio"] = mp.nstr(
        mp.mpf(out["lopsided_Rge"]) / mp.mpf(out["classical_Rge"]), 12)
    return out

def main():
    kmin, kmax, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rows = []
    for k in range(kmin, kmax + 1):
        rows.append(row(k))
        if k % 200 == 0:
            print(k, rows[-1]["lopsided_ratio"], flush=True)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"table.py {kmin}..{kmax} PASS -> {out}")

if __name__ == "__main__":
    main()
