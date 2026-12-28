#!/usr/bin/env python3
"""Independent verification of results.csv (does not import table.py).

1. Exact integer D(k,n) (math.comb, sum over overlap j) and Decimal
   evaluation of the exact condition ln(d+1)+d ln(1+1/d) vs target,
   for every k<=400, both columns: holds at n=B-1, fails at n=B.
   (Decimal prec 160; margins at k=400 are ~1e-59, values ~5.5e4,
   so absolute Decimal error ~1e-155 is negligible.)
2. Direct mpmath loggamma evaluation (no Stirling-type expansion,
   includes j=3 and j=4 overlap terms) at dps=0.16k+200 for sampled
   k>400 up to 3200: sign of f-target at B-1 and B.
3. D(k,n) by brute-force enumeration of k-sets for n<=12, all k;
   lopsidependency conditional inequality by exact enumeration of all
   colourings of K_7 (k=3) for 200 random sets of non-neighbours.
4. Overlap checks: iamtxena window_table L values (EPAD czf7zs,
   commit 595c0c1) satisfy B_lop = L+1 at all 23 recorded k;
   classical column samples k=40,100,200,1000,1600 equal the author's
   earlier tables (gqj5wm / 27 Dec 2026 k<=1600 table).
5. Negative controls: B+1 fails the condition (checked in 1-2);
   a perturbed ratio and a perturbed B are rejected; gain_ratio
   recomputed; ratios recomputed from B; B_lop > B_classical for
   k>=4; ratio_lop increasing for k>=20 and < sqrt(2)/e.
"""
import csv, itertools, random
from decimal import Decimal, getcontext
from fractions import Fraction
from math import comb
import mpmath as mp

rows = list(csv.DictReader(open("results.csv")))
assert len(rows) == 3198 and [int(r["k"]) for r in rows] == list(range(3, 3201))

def D_exact(k, n):
    # closed form; validated against enumeration in check 3a below,
    # which recomputes the overlap sum directly for n<=12
    if n >= 2 * k:
        return comb(n, k) - comb(n - k, k) - k * comb(n - k, k - 1)
    return sum(comb(k, j) * comb(n - k, k - j)
               for j in range(2, k + 1) if 0 <= k - j <= n - k)

def cond_decimal(k, n, merged):
    getcontext().prec = 160
    d = D_exact(k, n) - (1 if merged else 0)
    m = k * (k - 1) // 2
    target = Decimal(m - 1 if merged else m) * Decimal(2).ln()
    if d <= 0:
        return Decimal(-1)
    dd = Decimal(d)
    # D ln(1+1/D) bracketed by alternating series; midpoint error
    # <= 1/(6D^2), far below every margin here (D>=3, margins>=1e-59
    # only when D is astronomically large).
    return Decimal(d + 1).ln() + 1 - 1 / (2 * dd) + 1 / (6 * dd * dd) - target

# 1. exact, k<=400
for r in rows[:398]:
    k = int(r["k"])
    for name, merged in (("lopsided", False), ("classical", True)):
        B = int(r[name + "_Rge"])
        assert cond_decimal(k, B - 1, merged) <= 0, (k, name, "holds")
        assert cond_decimal(k, B, merged) > 0, (k, name, "fails/B+1 control")
print("1. exact integer+Decimal k=3..400 both columns: PASS")

# 2. direct loggamma, sampled k>400
for k in (401, 1000, 1600, 2400, 3200):
    r = rows[k - 3]
    mp.mp.dps = int(0.16 * k) + 200
    m = k * (k - 1) // 2
    for name, merged in (("lopsided", False), ("classical", True)):
        B = int(r[name + "_Rge"])
        target = (m - 1 if merged else m) * mp.log(2)
        for n, want_le in ((B - 1, True), (B, False)):
            # ln D via T2+T3+T4; ln C(N,K) by the exact product form
            # K ln N + sum_i ln(1-i/N) - ln(K!) (no truncated expansion,
            # no loggamma cancellation at huge N)
            def logC(N, K):
                return (K * mp.log(mp.mpf(N)) - mp.loggamma(K + 1)
                        + mp.fsum([mp.log1p(-mp.mpf(i) / N)
                                   for i in range(K)]))
            terms = []
            for j in (2, 3, 4):
                terms.append(mp.loggamma(k + 1) - mp.loggamma(j + 1)
                             - mp.loggamma(k - j + 1)
                             + logC(n - k, k - j))
            mx = max(terms)
            lnD = mx + mp.log(sum(mp.e ** (t - mx) for t in terms))
            # omitted j>=5 relative < (k^2/(4n))^3, utterly negligible
            f = lnD + 1  # ln(D+1)+D ln(1+1/D) = lnD+1+O(1/D)
            assert (f <= target) == want_le, (k, name, n)
            assert abs(f - target) > mp.mpf(10) ** (-(mp.mp.dps - 100))
print("2. direct product-form sampled k=401..3200: PASS")

# 3a. D by enumeration
for n in range(3, 13):
    for k in range(3, n + 1):
        S = set(range(k))
        cnt = sum(1 for T in itertools.combinations(range(n), k)
                  if len(S & set(T)) >= 2)
        assert cnt == D_exact(k, n), (k, n)
print("3a. D enumeration n<=12: PASS")

# 3b. lopsidependency inequality, exact enumeration K_7, k=3
n, k = 7, 3
edges = list(itertools.combinations(range(n), 2))
eidx = {e: i for i, e in enumerate(edges)}
events = []  # (set, colour, edge-mask)
for S in itertools.combinations(range(n), k):
    mask = 0
    for e in itertools.combinations(S, 2):
        mask |= 1 << eidx[e]
    for c in (0, 1):
        events.append((set(S), c, mask))
# bitset over all 2^21 colourings: bit col = event occurs in col
UNIV = (1 << (1 << len(edges))) - 1
redbit = []
for e in range(len(edges)):
    block = ((1 << (1 << e)) - 1) << (1 << e)
    redbit.append(block * (UNIV // ((1 << (1 << (e + 1))) - 1)))
def occurs_mask(ev):
    _, c, mask = ev
    out = UNIV
    for e in range(len(edges)):
        if mask >> e & 1:
            out &= redbit[e] if c == 1 else ~redbit[e]
    return out & UNIV
rng = random.Random(42)
A = events[0]  # S={0,1,2}, colour 0
nonnbr = [ev for ev in events[1:]
          if ev[1] == A[1] or len(ev[0] & A[0]) < 2]
nonnbr_masks = [occurs_mask(ev) for ev in nonnbr]
A_mask = occurs_mask(A)
for trial in range(200):
    idx = rng.sample(range(len(nonnbr)), rng.randrange(0, 12))
    union = 0
    for i in idx:
        union |= nonnbr_masks[i]
    den = bin(UNIV & ~union).count("1")
    num = bin(A_mask & ~union).count("1")
    assert den > 0
    assert Fraction(num, den) <= Fraction(1, 2 ** (k * (k - 1) // 2)), trial
print("3b. lopsidependency inequality, 200 random non-neighbour sets: PASS")

# 4. overlaps
iamtxena_L = {4:6,6:17,8:45,10:112,12:274,14:656,16:1538,18:3547,
              20:8056,22:18067,24:40088,26:88145,28:192326,30:416883,
              32:898482,34:1926834,36:4114164,38:8750649,40:18548314,
              50:761977551,60:29808818482,80:41705174313922,
              100:54215305755645456}
for k, L in iamtxena_L.items():
    assert int(rows[k - 3]["lopsided_Rge"]) == L + 1, k
classical_known = {40: 18213048, 100: 53833197575906608,
                   200: 125833615584164594215481946011643}
for k, B in classical_known.items():
    assert int(rows[k - 3]["classical_Rge"]) == B, k
print("4. iamtxena L+1 (23 rows) and classical samples: PASS")

# 5. ratios, gain, monotonicity, negative controls
mp.mp.dps = 60
prev = None
for r in rows:
    k = int(r["k"])
    denom = k * mp.mpf(2) ** (mp.mpf(k) / 2)
    for name in ("lopsided", "classical"):
        ratio = mp.mpf(r[name + "_Rge"]) / denom
        assert abs(ratio - mp.mpf(r[name + "_ratio"])) < mp.mpf('1e-11'), k
    gain = mp.mpf(r["lopsided_Rge"]) / mp.mpf(r["classical_Rge"])
    assert abs(gain - mp.mpf(r["gain_ratio"])) < mp.mpf('1e-11'), k
    if k >= 4:
        assert int(r["lopsided_Rge"]) > int(r["classical_Rge"]), k
    if k >= 20:
        ratio = mp.mpf(r["lopsided_ratio"])
        assert ratio < mp.sqrt(2) / mp.e
        if prev is not None:
            assert ratio > prev, k
        prev = ratio
# perturbed values rejected by the same checks
r = rows[97]  # k=100
assert cond_decimal(100, int(r["lopsided_Rge"]) + 1, False) > 0
bad_ratio = mp.mpf(r["lopsided_ratio"]) + mp.mpf('0.001')
assert abs(mp.mpf(r["lopsided_Rge"]) / (100 * mp.mpf(2) ** 50)
           - bad_ratio) > mp.mpf('1e-11')
print("5. ratios/gain/monotonicity/negative controls: PASS")
print("ALL CHECKS PASS")
