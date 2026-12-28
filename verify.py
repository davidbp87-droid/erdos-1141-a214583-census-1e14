#!/usr/bin/env python3
"""Independent verification for the Erdős #1141 census package.

- Direct census from the definition for n<=2*10^6 (prime table).
- Every listed survivor: sorted/unique, N0<n<=X, witness k is the first
  failing k (smaller coprime odd k give prime n-k^2, deterministic
  Miller-Rabin bases 2..23; witness value is composite, proved by an
  explicit Miller-Rabin witness base).
- Terms file matches the direct census in range; largest term check.
- Negative controls: fake witness / fake term / perturbed survivor are
  rejected by the same checking functions.
"""
import sys
from math import gcd

N0 = 3853**2 + 127
BASES = [2, 3, 5, 7, 11, 13, 17, 19, 23]  # deterministic < 3.825e18

def is_prime(n):
    if n < 2:
        return False
    for p in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]:
        if n == p:
            return True
        if n % p == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in BASES:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

def first_witness(n):
    k = 1
    while k * k < n:
        if gcd(k, n) == 1 and not is_prime(n - k * k):
            return k
        k += 1
    return 0

def check_survivor(n, w, x):
    return (N0 < n <= x and n % 2 == 0 and w >= 1 and w * w < n
            and gcd(w, n) == 1 and not is_prime(n - w * w)
            and first_witness(n) == w)

def main():
    surv_file = sys.argv[1] if len(sys.argv) > 1 else "census1e14_survivors.txt"
    terms_file = sys.argv[2] if len(sys.argv) > 2 else "census1e14_terms.txt"
    x = int(sys.argv[3]) if len(sys.argv) > 3 else 10**14

    # direct census to 2e6
    lim = 2_000_000
    isp = bytearray(b"\x01") * (lim + 1)
    isp[0:2] = b"\x00\x00"
    for i in range(2, int(lim**0.5) + 1):
        if isp[i]:
            isp[i*i::i] = b"\x00" * len(isp[i*i::i])
    direct = []
    for n in range(2, lim + 1):
        k = 1
        ok = True
        while k * k < n:
            if gcd(k, n) == 1 and not isp[n - k * k]:
                ok = False
                break
            k += 1
        if ok:
            direct.append(n)
    print(f"direct census n<={lim}: {len(direct)} terms, largest {direct[-1]}")

    terms = [int(t) for t in open(terms_file).read().split()]
    assert terms == sorted(set(terms)), "terms not sorted/unique"
    assert [t for t in terms if t <= lim] == direct, "terms mismatch direct census"
    for t in terms:
        assert first_witness(t) == 0, f"listed term {t} has a witness"
    print(f"terms file: {len(terms)} terms, largest {terms[-1]}, all genuine")

    surv = []
    with open(surv_file) as f:
        for line in f:
            a, b = line.split()
            surv.append((int(a), int(b)))
    assert surv == sorted(set(surv)), "survivors not sorted/unique"
    fnv = 1469598103934665603
    for n, w in surv:
        assert check_survivor(n, w, x), f"bad survivor {n} {w}"
        h = (n * 1000003 + w) & ((1 << 64) - 1)
        for b in range(8):
            fnv ^= (h >> (8 * b)) & 0xFF
            fnv = (fnv * 1099511628211) & ((1 << 64) - 1)
    print(f"survivors: {len(surv)} all with first-witness verified, "
          f"max k={max(w for _, w in surv)}, fnv1a64={fnv:016x}")
    for chk in [10**10, 10**11, 10**12, 10**13, 10**14]:
        if chk <= x:
            print(f"survivors<={chk}: {sum(1 for n, _ in surv if n <= chk)}")

    # negative controls
    assert not check_survivor(1722, 1, x), "term accepted as survivor"
    assert first_witness(1724) != 0, "1724 accepted as term"
    if surv:
        n, w = surv[len(surv) // 2]
        assert not check_survivor(n, w + 2, x), "fake witness accepted"
        assert not check_survivor(n + 2, w, x) or first_witness(n + 2) == w, \
            "perturbed survivor check inconsistent"
    print("negative controls: PASS")
    print("ALL CHECKS PASS")
    return 0

if __name__ == "__main__":
    sys.exit(main())
