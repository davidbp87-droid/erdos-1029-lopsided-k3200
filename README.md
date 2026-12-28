# Erdős #1029 ($100) — exact symmetric lopsided local-lemma Ramsey bound, k=3..3200

**Outcome: finite PARTIAL result only.** For each k=3..3200, the exact
largest n certified by the symmetric lopsided Lovász Local Lemma with
split (per-colour) events at fair bias, giving R(k) >= B_lop(k) = n+1,
in `results.csv`, alongside the classical merged-event symmetric LLL
bound for comparison. This does not solve Erdős #1029, does not improve
Spencer's asymptotic constant sqrt(2)/e, and is not a prize claim,
although #1029 carries Erdős's $100 prize for a proof ($1000 disproof).
Recolouring arguments (Gu, Zenodo 25217076, 14 Dec 2026; López/Lu,
Dec 2026) report asymptotically stronger second-order lower bounds;
no Ramsey record for any k is claimed here.

Author: David Balsa <davidbp87@gmail.com>. Consent: yes, David
authorised the work, publication and submission. Produced with
Muse (Meta), model Muse Spark 1.3, with adversarial self-review.
David has not personally checked the mathematics. No peer review.

## Method and proof of the lopsidependency inequality

Colour the edges of K_n independently, fair. Bad events A(S,c), one per
k-set S and colour c: "S is monochromatic in colour c", p = 2^(-m),
m = C(k,2). Join A(S,c) to A(T,1-c) iff |S∩T| >= 2. The degree is

  D(k,n) = #{T : |T∩S| >= 2} = C(n,k) - C(n-k,k) - k·C(n-k,k-1).

Claim: for any set 𝒮 of non-neighbours of A = A(S,c) with
Pr(no event of 𝒮 occurs) > 0, Pr(A | no event of 𝒮 occurs) <= p.
Proof: condition on the colours y of the edges outside S. Opposite-colour
non-neighbours meet S in at most one vertex, so they depend only on y.
Same-colour non-neighbours, for fixed y, forbid a family of colourings
x of the edges inside S that is downward closed in colour c (recolouring
an edge away from c cannot create a c-clique). If the all-c colouring x*
is admissible for this y, downward closure makes every x admissible, so
Pr(A | y, 𝒮 avoided) = 2^(-m) = p; if x* is inadmissible the conditional
probability is 0. Averaging over y gives the claim. ∎

Hence the symmetric lopsided local lemma (Erdős–Spencer 1991) applies:
if p <= D^D/(D+1)^(D+1), i.e.

  ln(D+1) + D·ln(1+1/D) <= m·ln 2,

some colouring of K_n has no monochromatic K_k, so R(k) > n.
B_lop(k) is n_max+1 for the largest such n. The classical column is the
merged-event version (one event per k-set, p = 2^(1-m), degree D-1,
target (m-1)·ln 2) from the author's earlier tables.

## Result and landmarks

3198 rows k=3..3200. B_lop exceeds the classical bound for every k>=4,
by a factor 1.0184 at k=40 (18,548,315 vs 18,213,048), 1.00710 at
k=100, 1.00349 at k=201, 1.000434 at k=1600 and 1.000217 at k=3200
(gain ~ 2·ln2/k, as theory predicts). The ratio B_lop/(k·2^(k/2))
rises from 0.442226 at k=40 to 0.481529 at k=100, 0.498157 at k=201,
0.516445 at k=1600 and 0.518182 at k=3200, approaching sqrt(2)/e =
0.520260… from below, faster than the classical column (0.516221 at
k=1600, 0.518070 at k=3200). At the 23 values k=4,6,…,40,50,60,80,100
recorded by iamtxena (below), B_lop = L+1 exactly, where L was their
last n certified by the weaker test e(D+1) <= 2^m: so at those k the
exact symmetric test certifies no n beyond their L.

## Prior work and novelty (checked 2026-12-28, before computing and again before publishing)

- iamtxena, EPAD czf7zs VERIFIED 26 Dec 2026 (repo
  iamtxena/erdos-1029-partial, commit 595c0c1): Shearer/lopsided
  threshold asymptotics; finite certified window L <= N_{1/2}(k) <= U-1
  at 23 sparse k<=100 only, L from the test e(D+1) <= 2^m. The reviewer
  computed thresholds up to k=1600 but no exact table was published.
  This package tabulates the exact symmetric-lopsided threshold at
  every k=3..3200; it does not duplicate or supersede their theorem.
- Author's classical tables: k<=200 EPAD gqj5wm VERIFIED 26 Dec 2026;
  k=201..1600 computed 27 Dec 2026 (repo
  erdos-1029-classical-bounds-k1600). The classical column here
  recomputes/extends that comparison to k=3200; the lopsided column
  is the new content.
- Iban Ameztoy, EPAD onwv04 VERIFIED 27 Dec 2026: exact feasibility of
  a two-sided product test; not a Ramsey bound table.
- Gu (Zenodo 25217076, 14 Dec 2026) and López/Lu (Dec 2026):
  recolouring lower bounds with stronger second-order term
  (+(1/2)ln k resp. +(5/6)ln k in place of -(3/2)ln k); asymptotic,
  no finite exact lopsided table. Declared so the bounds here are not
  mistaken for best known.
- OEIS A059442 read directly 28 Dec 2026 (entry #97, 2 Dec 2026,
  including Links and b-file): Ramsey array, no lopsided threshold
  table. Zenodo/DataCite (query "Erdos 1029 Ramsey lopsided" total=0;
  broader query returns only Sason's LLL survey), EPAD #1029
  submissions (czf7zs, onwv04, gqj5wm only), teorth/erdosproblems
  issues (none for 1029), GitHub repo search: no exact
  symmetric-lopsided threshold table beyond iamtxena's 23 rows located.
  Dated negative search, not a priority proof.

## Exactness

k<=200: exact integer D (math.comb) with Decimal (100-digit) evaluation
of the exact condition, series-bracketed. k>200: mpmath at
dps = 0.16k+120 digits, ln D by the expansion in `table.py` whose
omitted terms are rigorously bounded and asserted < margin/1000 for
every row (margins recorded in the CSV; smallest fail margin
7.4e-483 at k=3200, still >> rounding ~1e-626 and expansion error).
See the `table.py` docstring for the error bounds.

## Verification (adversarial, second implementation, negative controls)

`verify.py` (imports nothing from `table.py`):
1. Exact integer D + Decimal (160-digit) condition for every k<=400,
   both columns: holds at B-1, fails at B (so B+1 is not certified).
2. Direct mpmath product-form evaluation (no expansion; overlap terms
   j=2,3,4) at higher precision for sampled k=401..3200.
3. D by brute-force enumeration (n<=12); the lopsidependency
   inequality by exact enumeration of all colourings of K_7 (k=3)
   for 200 random sets of non-neighbours.
4. Overlaps: B_lop = L+1 at all 23 iamtxena rows; classical samples
   k=40,100,200 equal the earlier verified table.
5. Ratios/gain recomputed, monotonicity for k>=20, ratio < sqrt(2)/e,
   perturbed B and ratio rejected (negative controls).
`ALL CHECKS PASS`. Clean-copy `./run.sh` regenerates the table in
4 parallel chunks (nice -n 10; ~8.5 min wall in clean-copy test,
~10 min CPU) and reruns verification. Requires Python 3 + mpmath.
SHA256SUMS included.

## Limitations

Finite table of one proof method only; no asymptotic improvement, no
prize claim, no Ramsey record (explicit constructions and recolouring
arguments beat these bounds). Novelty is a dated search result; the
EPAD reviewer of czf7zs computed (unpublished) thresholds to k=1600.
