"""Independent syndrome and Walsh checks for Sections 2, 3, 5, 7 and 8."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path
import json


def coeffs():
    def k(j, i):
        return sum((-1)**s * 3**(j-s) * comb(i, s) * comb(9-i, j-s)
                   for s in range(j+1))

    slack = [F(10 + 2*k(1, i) + k(2, i) - 4*(-1)**i, 512) for i in range(10)]
    slack[1] -= F(2, 13)
    slack[2] -= F(1, 13)
    assert slack == [F(3, 4), F(85, 208), F(31, 104), F(1, 4),
                     F(1, 8), F(1, 16), 0, 0, 0, F(1, 16)]
    amounts = (130-169*slack[0])/169
    assert amounts / slack[2] == F(2, 31)
    assert amounts * max(4/slack[1], 2/slack[2]) == F(16, 85)
    assert F(24, 31) < (2-F(26, 31))**2
    assert 7*F(16, 85) < (12-28*F(3, 8))**2
    # Compare quadratic functions by evaluation on a unisolvent grid.
    for z, loss, diff in product((-1, F(0), F(1)), repeat=3):
        p, q = F(1+z, 2), F(1-z, 2)
        a, b = F(loss+diff, 2), F(loss-diff, 2)
        low = 120*(p*p+q*q)-24*(p*a+q*b)-16*(13*p*q-p*b-q*a+a*b)
        assert low == 8+112*z*z-4*loss-20*z*diff-4*loss**2+4*diff**2
    print("exact slack, Gram, leakage and overlap constants OK")


def walsh(a):
    step = 1
    while step < len(a):
        for i in range(0, len(a), 2*step):
            for j in range(i, i+step):
                a[j], a[j+step] = a[j]+a[j+step], a[j]-a[j+step]
        step *= 2
    return a


def graph():
    words = {sum(1 << (int(c)-1) for c in s) for s in
             ["", "267", "459", "2368", "3589", "23456789", "147", "1246",
              "1579", "1234678", "1345789", "1235689"]}
    errors = [0]
    for i in range(9):
        a = 1 << i
        b = (1 << ((i-1) % 9)) | (1 << ((i+1) % 9))
        errors.extend([a, b, a | b])
    assert len({x ^ e for x in words for e in errors}) == 336
    ordered = Counter(x ^ e ^ f for x, e, f in product(words, errors, errors))
    # Fourier multiplier from weights of cycle graph stabilizers.
    spec = walsh([int(i in words) for i in range(512)])
    for t in range(512):
        prev = (t >> 1) | ((t & 1) << 8)
        nxt = ((t << 1) & 511) | (t >> 8)
        wt = (t | (prev ^ nxt)).bit_count()
        spec[t] *= (28-4*wt)**2
    assert walsh(spec) == [512*ordered[t] for t in range(512)]
    hist = Counter(ordered[t] for t in range(512) if t not in words)
    assert hist == {12:16,16:240,20:216,24:16,28:12}
    print("outside the known code:", sorted(hist.items()))


def syndrome_parity():
    # Translation reduces the four-distinct case to a pair of directions.
    for k in (3, 4, 5):
        for a, b in combinations(range(1, 2**k), 2):
            outer = 0
            for u in (a, b, a ^ b):
                for i in range(k):
                    if (u >> i) & 1:
                        outer ^= u << (k*i)
            assert outer
    print("translated four-point second moments nonzero in 3,4,5 bits")


TRIPLES = {
    "1": "000 145 167 246 257 347 347 356 356",
    "4": "011 044 066 257 257 347 347 356 356",
    "5": "011 044 077 246 257 347 356 356 356",
    "6": "033 044 044 167 167 257 257 356 356",
    "9": "044 044 077 123 167 257 356 356 356",
    "12": "022 145 167 246 257 347 347 356 356",
}


def paired(a, b):
    # Low nine bits X, high nine Z.
    return (((a & (b >> 9)) ^ (b & (a >> 9))) & 511).bit_count() % 2


def transform(spec, data):
    # Derive the centralizer by Gaussian elimination on the syndrome map.
    sites = spec.split()
    columns = [int(s[j]) for j in range(2) for s in sites]
    pivots, basis = {}, []
    for j, label in enumerate(columns):
        v = 1 << j
        while label:
            b = label.bit_length()
            if b not in pivots:
                pivots[b] = label, v
                break
            old, m = pivots[b]
            label ^= old
            v ^= m
        if not label:
            basis.append(v)
    assert len(basis) == 15

    def character(v):
        return sum(paired(v, w) << j for j, w in enumerate(basis))

    # Two elements of the centralizer have the same character on it
    # exactly when they differ by a check.
    images = [0]
    for w in basis:
        g = character(w)
        images += [x ^ g for x in images]
    assert len(set(images)) == 4096

    freq = [0]*len(images)
    for word, weight in data.items():
        x = sum(1 << i for i, p in enumerate(word) if p in "XY")
        z = sum(1 << i for i, p in enumerate(word) if p in "ZY")
        freq[character(x + (z << 9))] += weight
    values = walsh(freq.copy())
    return min(13*u-64*freq[h] for u, h in zip(values, images))


if __name__ == "__main__":
    coeffs()
    graph()
    syndrome_parity()
    data = json.loads(Path(__file__).with_name("weights.json").read_text())
    for k, sites in TRIPLES.items():
        entry = data[k]
        mu = transform(sites, entry)
        bound = F(mu, 2*mu+78*sum(entry.values()))
        assert mu > 0 and bound > F(1, 454)
        # Increase only the weight on the identity above the entire previous sum.
        bad = entry.copy()
        bad["I"*9] = 1+sum(entry.values())
        assert transform(sites, bad) < 0
        print("id", k, "minimum", mu, "loss at least", bound, "mutation fails")
