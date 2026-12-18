"""Integer verification of the three-check exclusions. Run with assertions enabled."""
import json
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations
from pathlib import Path

# (half-deficit pair, rank-one syndromes); a zero in the second
# column stands instead for a whole site of local rank zero.
CASES = [
    ("11", "0"), ("12", "0"), ("11", "246"), ("11", "247"),
    ("12", "146"), ("12", "147"), ("12", "344"), ("12", "345"),
    ("12", "347"), ("12", "447"), ("12", "456"), ("01", "1"),
    ("01", "2"),
]
POINTS = range(1, 8)
LINES = sorted({tuple(sorted((i, j, i ^ j))) for i, j in combinations(POINTS, 2)})


def expand(spec):
    missing, special = (list(map(int, t)) for t in spec)
    counts = [4 - 2 * missing.count(i) for i in range(8)]
    out = [(0, i, i) for i in special]
    remaining = 9 - len(out)
    need = [counts[i] - 2 * special.count(i) for i in range(8)]
    for line in LINES:
        total = sum(need[i] for i in line) - remaining
        assert total >= 0 and not total % 2
        out.extend([line] * (total // 2))
    assert len(out) == 9
    assert Counter([0] + [i for s in out for i in s]) == Counter(dict(enumerate(counts)))
    return out


def classify():
    # Independently enumerate line multisets, rather than back-solving for them.
    gl = [(0,) + p for p in permutations(POINTS)
          if all(p[i-1] ^ p[j-1] == p[(i ^ j)-1] for i, j in combinations(POINTS, 2))]
    assert len(gl) == 168

    def canonical(sites):
        return min(tuple(sorted(tuple(sorted(f[i] for i in s)) for s in sites)) for f in gl)

    actual = set()
    for n in (6, 8):
        for triads in combinations_with_replacement(LINES, n):
            c = Counter(i for s in triads for i in s)
            if any(v > 4 or v % 2 for v in c.values()):
                continue
            for rep in combinations_with_replacement(range(8), 9 - n):
                sites = triads + tuple((0, i, i) for i in rep)
                counts = Counter([0] + [i for s in sites for i in s])
                if max(counts.values()) <= 4 and all(v % 2 == 0 for v in counts.values()):
                    actual.add(canonical(sites))
    expected = {canonical(expand(spec)) for spec in CASES}
    assert actual == expected and len(actual) == 13
    print("GL(3,2) permutations", len(gl), "patterns", len(actual))


def swap(w):
    return ((w & 0x15555) << 1) | ((w >> 1) & 0x15555)


def commutes(x, y):
    return (swap(x) & y).bit_count() % 2 == 0


def decode(word):
    assert len(word) == 9 and word.count('I') >= 7
    return sum("IXZY".index(a) << (2*i) for i, a in enumerate(word))


def checks(sites):
    group = [0]
    for bit in (1, 2, 4):
        x = sum(((b & bit) != 0) << (2*i) for i, (_, b, _) in enumerate(sites))
        z = sum(((a & bit) != 0) << (2*i+1) for i, (a, _, _) in enumerate(sites))
        group += [g ^ x ^ z for g in group]
    assert len(set(group)) == 8
    assert all(commutes(a, b) for a in group for b in group)
    return group


def verify(k, data):
    group = checks(expand(CASES[k]))
    weights = {decode(w): a for w, a in data.items()}
    assert all(type(a) is int and a > 0 for a in weights.values())
    assert all(commutes(e, g) for e in weights for g in group)
    deduction = Counter()
    for e, a in weights.items():
        for g in group:
            deduction[e ^ g] += 64 * a
    terms = [(swap(e), a) for e, a in weights.items()]
    masks = [swap(group[i]) for i in (1, 2, 4)]
    minimum = None
    count = 0
    for v in range(1 << 18):
        if any((v & m).bit_count() % 2 for m in masks):
            continue
        value = 13 * sum(-a if (v & m).bit_count() % 2 else a for m, a in terms)
        value -= deduction[v]
        assert value > 0, (k, v, value)
        minimum = value if minimum is None else min(minimum, value)
        count += 1
    assert count == 32768
    print(k, len(data), sum(weights.values()), count, minimum)


if __name__ == "__main__":
    classify()
    path = Path(__file__).with_name("weights.json")
    certificate = json.loads(path.read_text())
    assert set(certificate) == set("1 4 5 6 9 12".split())
    print("id terms sum centralizing-labels min")
    for key, entry in certificate.items():
        verify(int(key), entry)
