#!/usr/bin/env python3
"""Second implementation (numpy segmented bitset over m=n/2, no wheel).

Recomputes the sieve survivors with n<=XALT (default 10^10) by AND-ing
periodic residue masks for every odd prime p<=127 over blocks of m, and
compares with the main census survivor list filtered to n<=XALT.
Different enumeration order and code path from census1141.c.
"""
import sys
import numpy as np

N0 = 3853**2 + 127

def odd_primes_127():
    sieve = bytearray(b"\x01") * 128
    sieve[0:2] = b"\x00\x00"
    for i in range(2, 12):
        if sieve[i]:
            sieve[i*i::i] = b"\x00" * len(sieve[i*i::i])
    return [i for i in range(3, 128) if sieve[i]]

def main():
    xalt = int(sys.argv[1]) if len(sys.argv) > 1 else 10**10
    surv_file = sys.argv[2] if len(sys.argv) > 2 else "census1e14_survivors.txt"
    primes = odd_primes_127()
    # mask tables: table[p][offset] = word with bit b = allowed m-residue
    tables = {}
    for p in primes:
        allowed = []
        for c in range(p):
            v = (2 * c) % p
            allowed.append(v == 0 or pow(v, (p - 1) // 2, p) == p - 1)
        tab = np.zeros(p, dtype=np.uint64)
        for off in range(p):
            w = 0
            for b in range(64):
                if allowed[(off + b) % p]:
                    w |= 1 << b
            tab[off] = w
        tables[p] = tab
    mmax = xalt // 2
    mmin = N0 // 2 + 1
    block = 1 << 26  # m values per block
    found = []
    m0 = mmin
    while m0 <= mmax:
        m1 = min(mmax, m0 + block - 1)
        L = m1 - m0 + 1
        W = (L + 63) // 64
        bits = np.full(W, np.uint64(0xFFFFFFFFFFFFFFFF), dtype=np.uint64)
        if L % 64:
            bits[-1] = np.uint64((1 << (L % 64)) - 1)
        widx = np.arange(W, dtype=np.uint64)
        for p in primes:
            offs = ((m0 + 64 * widx) % p).astype(np.int64)
            bits &= tables[p][offs]
        nz = np.nonzero(bits)[0]
        for w in nz:
            word = int(bits[w])
            while word:
                b = (word & -word).bit_length() - 1
                word &= word - 1
                found.append(2 * (m0 + 64 * int(w) + b))
        m0 = m1 + 1
    expected = []
    with open(surv_file) as f:
        for line in f:
            n = int(line.split()[0])
            if n <= xalt:
                expected.append(n)
    print(f"alt survivors n<={xalt}: {len(found)}")
    print(f"main survivors n<={xalt}: {len(expected)}")
    assert found == expected, "survivor lists differ"
    print("ALT PASS: survivor lists identical")
    return 0

if __name__ == "__main__":
    sys.exit(main())
