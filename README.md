# Erdős #1141 — exact census of A214583 to 10^14

**Result (finite partial, not a complete solution, no prize).** The integers
n ≤ 10^14 such that n − k² is prime for every k ≥ 1 with k² < n and
gcd(k, n) = 1 are exactly the 41 known terms of OEIS A214583, the largest
being 1722. In particular there is no term in (1722, 10^14]. This extends
the author's earlier census to 10^12 (Erdős Problem a Day submission
vvmwce, VERIFIED 2026-12-26) by a factor of 100, with a new implementation.
OEIS A214583 itself records no further terms below 10^10.

The infinitude question was already answered negatively in substance by
Alexeev–Putterman–Sawhney–Sellke–Valiant (arXiv:2604.06609, 2026),
deducing finiteness from Pollack (2017); that proof is ineffective
(Siegel), so it gives no explicit bound on the largest term. This package
supplies an explicit computational bound. It does not reprove finiteness,
is not a complete solution, and claims no prize.

## Numbers

- Sieve survivors (n in (N0, 10^14] passing all residue conditions):
  170055, each with a first failing witness k in
  `census1e14_survivors.txt` (max witness k = 41,
  FNV-1a64 of the survivor list = 1096decce94fa556).
- Survivor checkpoints: ≤10^10: 14; ≤10^11: 197; ≤10^12: 1636
  (matching vvmwce); ≤10^13: 16314; ≤10^14: 170055.
- Terms: 41, largest 1722 (`census1e14_terms.txt`).
- Census wall time: 718.599 s single-threaded, `nice -n 10`
  (`census1e14.log`).

## Method

Direct check from the definition for n ≤ N0 = 14,845,736. For n > N0:
n > 3 satisfying the property is even (k = 1), write n = 2m. Sieve lemma:
let p ≤ 127 be an odd prime and suppose n mod p is a nonzero quadratic
residue r². Let S be the primes s ≤ B with s ≡ ±r (mod p), B = 3853 chosen
so ∏S > 10^14 for every (p, r) (verified by exact integer arithmetic in
`products.py`; worst case B = 3853 at (p, r) = (113, 11), hence
N0 = B² + 127). If every s ∈ S shared a factor with n, each such prime
would divide n, so ∏S | n, contradicting ∏S > 10^14 ≥ n. Hence some
s ∈ S is coprime to n; n > B² + p gives s² < n − p, and p | n − s² with
n − s² > p, so n − s² is composite and n fails the property. Therefore
every term n > N0 satisfies: n mod p is 0 or a quadratic nonresidue for
all odd primes p ≤ 127.

`census1141.c` enumerates m by a wheel modulo M = 3·5·…·29 =
3,234,846,615 (16,329,600 allowed classes), applies the remaining primes
31..127 as periodic bit masks over the quotient t = (m − a)/M, then checks
every survivor directly from the definition with deterministic
Miller–Rabin (bases 2..23, valid below 3.825·10^18), recording the first
failing witness k.

## Verification

- `verify.py`: independent direct census to 2·10^6 (41 terms, largest
  1722); every survivor's witness rechecked as the *first* failing k;
  terms rechecked genuine; negative controls (term as survivor, 1724 as
  term, fake witness) rejected. Output in `verify.log`.
- `alt1141.py`: second implementation (numpy segmented bitset over m, no
  wheel, different enumeration) reproducing the survivor list to 10^10
  exactly. Output in `alt.log`.
- `products.py`: exact product condition for every (p, r), with a
  minimality negative control at the worst pair.
- Pilot controls: the same program at X = 10^12 reproduces the vvmwce
  counts (1636 survivors, 41 terms); at X = 10^13, 16314 survivors.
- Clean-copy run: see `clean_copy.log` (fresh copy of the package,
  `./run.sh 1000000000000`, outputs compared with the committed
  checkpoints and hashes).

## Novelty check (2026-12-28, before computing and repeated before publishing)

EPAD: only submission vvmwce (author's own, census to 10^12, VERIFIED
2026-12-26) located for #1141. OEIS A214583 / A224075 / A224076: 41 terms,
largest 1722, A224075 rows 1..41 only; no b-file or Links entry with a
census beyond 10^12 located; OEIS records no terms below 10^10 (cited
above). Zenodo/DataCite searches by problem number and sequence located
no #1141 census deposit. teorth/erdosproblems and the problem thread
record the finiteness claim (APSSV26b) and Tang's upper-bound note, no
explicit largest-term bound beyond 10^12 located. December 2026 claims
checked; no other author's complete claim is duplicated here. A negative
search is not a priority proof.

## Reproduce

```
./run.sh            # full census to 10^14 (nice -n 10), verify, alt to 10^10
./run.sh 1000000000000   # reduced run to 10^12 (checkpoint control)
```

Signed: David Balsa <davidbp87@gmail.com>. Consent to publish: yes.
AI disclosure: prepared with Muse (Meta) Spark 1.3; David Balsa authorised
this work and did not personally check the mathematics. No peer review.
Finite partial result only — not a complete solution, not prize-eligible.
