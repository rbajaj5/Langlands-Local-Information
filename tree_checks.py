"""Exhaustive checks on two finite binary trees. Python 3.10+, no packages."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import gcd, prod


def balls(depth, size, axis):
    """Encode each proper cylinder as a bit-set of grid positions."""
    return [sum(1 << pos for pos in range(size*size)
                if divmod(pos, size)[axis] >> (depth-level) == label)
            for level in range(1, depth+1) for label in range(1 << level)]


def check_laminar():
    depth, size = 2, 4
    a, b = (balls(depth, size, axis) for axis in (0, 1))
    counts = Counter()
    projections = 0
    for support in range(1 << (size*size)):
        left, right = ([support & x for x in family] for family in (a, b))
        if not all(x & y in (0, x, y) for x in left for y in right):
            continue
        counts[support.bit_count()] += 1
        if all(left[-size:]) and all(right[-size:]):
            projections += 1
    assert counts == {0: 1, 1: 16, 2: 120, 3: 160, 4: 88}
    assert projections == 2**(size-1)
    print("4 by 4 grid, compatible supports by cardinality", dict(sorted(counts.items())))
    print("  Supports with both projections full", projections)


def check_labels():
    for u, v in product(range(1, 5), repeat=2):
        h = min(u, v)
        pairs = list(product(range(1 << u), range(1 << v)))
        labels = [(x, y, (x >> (u-h)) ^ (y >> (v-h))) for x, y in pairs]
        # Equal frequencies in every two-variable projection imply
        # pairwise independence. Equal labels enforce matching prefixes.
        for i, j in ((0, 1), (0, 2), (1, 2)):
            hist = Counter((a[i], a[j]) for a in labels)
            assert len(hist) == 1 << ((u, v, h)[i] + (u, v, h)[j])
            assert len(set(hist.values())) == 1
        for x, y, z in labels:
            for a, b, w in labels:
                if z == w:
                    assert min(h, u-(x ^ a).bit_length()) == min(h, v-(y ^ b).bit_length())
    print("XOR partitions, uniform pair projections and shared depths pass for u,v from 1 to 4.")


def check_triplets(u, v):
    grid = list(product(range(1 << u), range(1 << v)))
    # The two integer depths are rescaled by a common denominator u*v.
    def scores(x, y):
        i = u - (x[0] ^ y[0]).bit_length()
        j = v - (x[1] ^ y[1]).bit_length()
        return v*i + u*j, min(v*i, u*j)

    pair = {(x, y): scores(x, y) for x in grid for y in grid}
    violations = 0
    for a, b, c in product(grid, repeat=3):
        avg, meet = zip(pair[a, b], pair[a, c], pair[b, c])
        assert meet.count(min(meet)) >= 2
        violations += avg.count(min(avg)) == 1
    observed = Fraction(violations, len(grid)**3)
    expected = Fraction(2, 3)*(1-Fraction(1, 4**u))*(1-Fraction(1, 4**v))
    assert observed == expected
    print(f"u={u} v={v}  mean violations={observed}  min violations=0")


def check_sieve_products():
    # Test the algebra of the asymptotic two-residue argument, without
    # claiming a rate of equidistribution for the arithmetic examples.
    checked = 0
    for primes in [(5,), (17,), (5, 7), (5, 7, 17)]:
        modulus = prod(primes)
        beta = prod(Fraction(p-1, p) for p in primes)
        def survival(shift):
            return prod((Fraction(p-2, p-1) for p in primes if shift % p),
                        start=Fraction(1))
        for w in range(1, modulus):
            if gcd(w, modulus) == 1:
                plus, minus = survival(1+w), survival(1-w)
                assert plus*minus <= survival(1) <= beta
                assert (1-(plus+minus)/2)/(4*(1-beta)) >= Fraction(1, 8)
                checked += 1
    print("Two-residue product inequalities passed for", checked, "unit ratios.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    check_laminar()
    check_labels()
    for u, v in combinations_with_replacement(range(1, 4), 2):
        check_triplets(u, v)
    check_sieve_products()
