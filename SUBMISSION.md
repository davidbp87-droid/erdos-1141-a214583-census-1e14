# Submission — Erdős #1141 (finite partial)

Claim: the integers n ≤ 10^14 such that n − k² is prime for every k ≥ 1
with k² < n and gcd(k, n) = 1 are exactly the 41 known terms of OEIS
A214583, the largest being 1722; no term in (1722, 10^14]. This extends
the author's census to 10^12 (submission vvmwce, VERIFIED 2026-12-26) by
a factor of 100 with a new implementation (wheel modulo 3·5·…·29,
periodic masks for primes 31..127, direct survivor check with witnesses;
170055 survivors, max witness k = 41, FNV-1a64 1096decce94fa556;
checkpoints 14 / 197 / 1636 / 16314 / 170055 at 10^10..10^14).
Finiteness itself was already claimed in 2026 (APSSV26b via Pollack,
ineffective); this is an explicit computational bound only — not a
complete solution, not prize-eligible. OEIS A214583 records no terms
below 10^10. Novelty checked 2026-12-28 before computing and before
publishing (EPAD, OEIS incl. b-files/Links, Zenodo/DataCite,
teorth/December-2026 claims; negative search, not a priority proof).

Repository: https://github.com/davidbp87-droid/erdos-1141-a214583-census-1e14

Signed: David Balsa <davidbp87@gmail.com>. Consent to publish: yes.
AI disclosure: prepared with Muse (Meta) Spark 1.3; David Balsa
authorised this work and did not personally check the mathematics.
No peer review.
