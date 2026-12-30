#!/usr/bin/env python3
"""Door 3 finding: the obstruction size has a SECOND valuation layer (2026-06-05).

(1+x) is the unique hardness prime (verified at N = 2k in f87_beyond_x1_scout.py: no other irreducible
governs hard/soft). But the OTHER shared factors are not inert. Writing g = gcd(p1,p2) = (1+x)^m · g_rest with
g_rest coprime to (1+x) (the shared "other-frequency" content), the obstruction size obeys a refined
body bound:

  max obstruction over hard pairs with deg(g_rest) = d   =   2k - 3 - 2d.

Derivation: the gcd-formula size is popcount(p1/g) + popcount(p2/g); deg(p_i/g) <= (k-1) - deg(g),
deg(g) = m + d >= 1 + d, so popcount(p_i/g) <= k - 1 - d, and an odd sum of two such maxes at 2k-3-2d.
The §7.7 bound 2k-3 is the d=0 (coprime-apart-from-1+x) face. This script checks (1) the ACTUAL minimal
odd obstruction realises the layered cap, k=4,5,6, (2) the gcd-formula cap = 2k-3-2d, k=4..10, and (3) that
one pair reaches min(2W-1, 2k-3-2d) at every k, W and d: the folding that proves it (F103 §7.7) and the minimum
over every multiple that fits the chain.
"""
from __future__ import annotations

import sys
from itertools import combinations
from collections import Counter

def deg(p): return p.bit_length() - 1
def popcount(x): return bin(x).count("1")

def gf2_divmod(a, b):
    q, db = 0, deg(b)
    while a and deg(a) >= db:
        sh = deg(a) - db; q ^= 1 << sh; a ^= b << sh
    return q, a

def gf2_gcd(a, b):
    while b: a, b = b, gf2_divmod(a, b)[1]
    return a

ONEPX = 0b11

def g_rest_degree(p1, p2):
    """deg of the non-(1+x) part of gcd(p1,p2)."""
    g = gf2_gcd(p1, p2)
    while g != 1 and gf2_divmod(g, ONEPX)[1] == 0:
        g = gf2_divmod(g, ONEPX)[0]
    return deg(g) if g > 1 else 0

def valuation(p, phi=ONEPX):
    v = 0
    while p != 0 and gf2_divmod(p, phi)[1] == 0:
        p = gf2_divmod(p, phi)[0]; v += 1
    return v

def gcd_formula_size(p1, p2):
    g = gf2_gcd(p1, p2)
    return popcount(gf2_divmod(p1, g)[0]) + popcount(gf2_divmod(p2, g)[0])

def even_masks(k):
    return [m for m in range(1, 1 << k) if popcount(m) % 2 == 0]

def min_odd_dependence(masks):
    masks = sorted(set(masks))
    for size in range(3, len(masks) + 1, 2):
        for combo in combinations(masks, size):
            x = 0
            for m in combo: x ^= m
            if x == 0: return size
    return 0

def gf2_mul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1; b >>= 1
    return r

def fold(p, n):
    """p modulo x^n + 1: the exponents read modulo n."""
    r = 0
    for i in range(p.bit_length()):
        if p >> i & 1: r ^= 1 << (i % n)
    return r

def reaching_pair(k, W, d):
    """x + x^(l-1) and 1 + x^(l-1) with words of l letters, shifted by x^d; l = k - d, or W + 1 where the windows bind."""
    l = min(k - d, W + 1)
    return ((1 << 1) | (1 << (l - 1))) << d, (1 | (1 << (l - 1))) << d

def min_odd_multiple(p1, p2, W):
    """The smallest odd relation of the pair on W windows, over every multiple s of (p2/g, p1/g) that fits."""
    g = gf2_gcd(p1, p2)
    a, b = gf2_divmod(p1, g)[0], gf2_divmod(p2, g)[0]
    sizes = [popcount(gf2_mul(a, s)) + popcount(gf2_mul(b, s)) for s in range(1, 1 << max(W - max(deg(a), deg(b)), 0))]
    return min((n for n in sizes if n % 2), default=0)


def main():
    print("=" * 84)
    print("Door 3: the obstruction-size second layer  max(size | deg g_rest = d) = 2k-3-2d")
    print("=" * 84)

    ok = True
    print("\n  (1) ACTUAL minimal odd obstruction, layered cap (k=4,5,6, N=2k saturated):")
    for k in (4, 5, 6):
        N = 2 * k; W = N - k + 1
        masks = even_masks(k)
        cap = {}
        for p1, p2 in combinations(masks, 2):
            if valuation(p1) == valuation(p2): continue  # soft
            d = g_rest_degree(p1, p2)
            S = {p1 << w for w in range(W)} | {p2 << w for w in range(W)}
            s = min_odd_dependence(S)
            cap[d] = max(cap.get(d, 0), s)
        line = []
        for d in sorted(cap):
            pred = 2 * k - 3 - 2 * d
            hit = (cap[d] == pred)
            ok = ok and hit
            line.append(f"d={d}:max={cap[d]}(={pred}{'' if hit else ' MISMATCH'})")
        ok = ok and sorted(cap) == list(range(k - 2))                 # every degree 0..k-3 occurs
        print(f"    k={k}: " + "  ".join(line))

    print("\n  (2) gcd-formula cap = 2k-3-2d (the derivable bound), k=4..10:")
    for k in range(4, 11):
        masks = even_masks(k)
        cap = {}
        for p1, p2 in combinations(masks, 2):
            if valuation(p1) == valuation(p2): continue
            d = g_rest_degree(p1, p2)
            cap[d] = max(cap.get(d, 0), gcd_formula_size(p1, p2))
        allhit = cap == {d: 2 * k - 3 - 2 * d for d in range(k - 2)}
        ok = ok and allhit
        caps = ", ".join(f"d={d}:{cap[d]}" for d in sorted(cap))
        print(f"    k={k:>2}: 2k-3={2*k-3:>2}  layered caps [{caps}]  {'OK' if allhit else 'MISMATCH'}")

    print("\n  (3) the cap is reached at every k, W and d:")
    for l in range(3, 41):
        a, b = (1 << (l - 1)) - 2, (1 << (l - 1)) - 1                # x + ... + x^(l-2) and 1 + ... + x^(l-2)
        for q, n in ((a, l - 2), (b, l - 1)):                       # every residue once, and a shift only permutes them
            ok = ok and fold(q, n) == (1 << n) - 1 == fold(q << 1, n)
    grid = [(k, W, d) for k in range(3, 10) for d in range(k - 2) for W in range(2, k + 3)]
    miss = []
    for k, W, d in grid:
        p1, p2 = reaching_pair(k, W, d)
        if g_rest_degree(p1, p2) != d or min_odd_multiple(p1, p2, W) != min(2 * W - 1, 2 * k - 3 - 2 * d):
            miss.append((k, W, d))
    ok = ok and not miss
    print(f"    folding: words of 3 to 40 letters; minimum over all multiples: {len(grid)} cases, k = 3..9, "
          f"{len(miss)} off")

    print(f"\n  ALL second-layer checks: {'OK' if ok else 'SOME MISMATCH'}")
    print("  reading: with hard read off the (1+x) valuation (F103 §7.7), the shared non-(1+x) factor degree d")
    print("  shrinks the obstruction by 2 per degree. The size law is layered: max = min(2W-1, 2k-3-2d).")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
