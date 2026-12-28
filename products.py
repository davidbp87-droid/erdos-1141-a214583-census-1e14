#!/usr/bin/env python3
"""Exact product condition for the sieve lemma (Erdos #1141, X=10^14).

For each odd prime p<=127 and each r with 1<=r<p, r^2 a nonzero square
mod p (r and p-r give the same class pair), find the least B such that
the product of the primes s<=B with s = +/-r (mod p) exceeds X.
Prints the worst B over all (p,r) and N0 = B^2 + 127.
Exact integer arithmetic throughout.
"""
import sys

X = 10**14

def primes_upto(n):
    sieve = bytearray(b"\x01") * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(n**0.5) + 1):
        if sieve[i]:
            sieve[i*i::i] = b"\x00" * len(sieve[i*i::i])
    return [i for i in range(n + 1) if sieve[i]]

def main():
    small = [p for p in primes_upto(127) if p > 2]
    cand = primes_upto(200000)
    worst = (0, None, None)
    rows = []
    for p in small:
        for r in range(1, (p - 1) // 2 + 1):
            prod = 1
            B = None
            for s in cand:
                if s % p == r or s % p == p - r:
                    prod *= s
                    if prod > X:
                        B = s
                        break
            assert B is not None, (p, r)
            rows.append((p, r, B))
            if B > worst[0]:
                worst = (B, p, r)
    B, p, r = worst
    print(f"X={X}")
    print(f"pairs (p,r) checked: {len(rows)}")
    print(f"worst B={B} at p={p} r={r}")
    print(f"N0=B^2+127={B*B+127}")
    # negative control: product up to B-1 must not exceed X for worst pair
    prod = 1
    for s in cand:
        if s < B and (s % p == r or s % p == p - r):
            prod *= s
    assert prod <= X, "B not minimal for worst pair"
    prod *= B
    assert prod > X
    print("negative control (B minimal at worst pair): PASS")
    return 0

if __name__ == "__main__":
    sys.exit(main())
