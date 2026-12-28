# Submission — Erdős #1029 ($100), finite partial result

From: David Balsa <davidbp87@gmail.com>
Consent to publish: yes.
AI disclosure: produced with Muse (Meta), model Muse Spark 1.3, with
adversarial self-review. David authorised the work, publication and
submission and has not personally checked the mathematics. No peer review.

Claim (finite PARTIAL only; #1029 remains open, no prize claim):
exact symmetric lopsided local-lemma (split-event, fair bias) Ramsey
lower bound B_lop(k) with R(k) >= B_lop(k) for every k=3..3200,
tabulated in results.csv with the classical merged-event LLL bound
alongside. B_lop exceeds the classical bound for all k>=4 (factor
1.0184 at k=40: 18,548,315 vs 18,213,048; 1.000434 at k=1600;
1.000217 at k=3200); ratio B_lop/(k·2^(k/2)) reaches 0.518182 at
k=3200, approaching Spencer's sqrt(2)/e from below. At iamtxena's 23
recorded k<=100 (EPAD czf7zs VERIFIED), B_lop = L+1 exactly, so the
exact symmetric test certifies no n beyond their L there. Recolouring
arguments (Gu Zenodo 25217076; López/Lu Dec 2026) are asymptotically
stronger; no Ramsey record is claimed.

Novelty checked 2026-12-28 before computing and before publishing:
EPAD #1029 (czf7zs 23 sparse rows k<=100, onwv04, own gqj5wm),
OEIS A059442 entry/Links/b-file read directly, Zenodo/DataCite,
teorth/erdosproblems issues, GitHub search — no exact
symmetric-lopsided threshold table beyond the 23 rows located
(dated negative search, not a priority proof; the czf7zs reviewer
computed unpublished thresholds to k=1600).

Verification: exact integer+Decimal k<=400 both columns, direct
loggamma samples to k=3200, brute-force D and lopsidependency
enumeration, overlap checks, negative controls, clean-copy run.sh;
ALL CHECKS PASS. SHA256SUMS in repo.

Repository: https://github.com/davidbp87-droid/erdos-1029-lopsided-k3200
