"""Check the constructions of ALMOST.md with exact integer enclosures."""
from itertools import product
from math import gcd, prod
from unittest import TestCase, main

from mediant import residue
from test_ultrafilter import columns, common_digits, crt, det, transform
from ultrafilter_check import RAYS

FACTORS = (4, 3, 5, 7, 11, 13, 17, 19, 23)
BASE = prod(FACTORS)
PREFIX = [0, 1, 1, 1, 2, 2, 3, 1, 5, 2, 23]
X, Y = list(columns(PREFIX))[-2:]


def combine(x, y, a):
    return x[0] + a*y[0], x[1] + a*y[1]


def local(w, d, r):
    if r == 4:
        return {1: (1, 3), 2: (1, 1), 4: (1, 0)}[gcd(d, 4)]
    return w if d % r else (1, 1)


def stage(w, d, factors):
    """Here d=1 selects the sharp unit near miss."""
    m = prod(factors)
    targets = [(r, local(w, d, r)) for r in factors]
    conditions = []
    for r, z in targets:
        p = 2 if r == 4 else r
        avoid = [z] + (list(RAYS) if p == 23 else [])
        choice = next(j for j in range(p) if all(
            det(combine(X, Y, j), t) % p for t in avoid))
        conditions.append((r, choice))
    a = m + crt(conditions)
    u = combine(X, Y, a)
    t = crt([(r, -det(Y, z)*pow(det(u, z), -1, r)) for r, z in targets])
    b = 2*m+t-int(d == 1)
    return [a, b, 2] if d == 1 else [a, b]


def hits(v):
    return sum(v) % 4 == 0 and any(det(v, w) % (BASE//4) == 0 for w in RAYS)


class AlmostTests(TestCase):
    def check_case(self, w, d, factors):
        m = prod(factors)
        c = residue(w, m)
        word = stage(w, d, factors)
        path = list(columns(PREFIX+word))
        self.assertFalse(any(hits(v) for v in path))
        if d == 1:
            u, v, last = path[-3:]
            target = combine(u, v, 1)
            self.assertEqual(last, combine(u, v, 2))
            self.assertTrue(hits(target))
        else:
            target = path[-1]
        p, q = transform(w, target)
        self.assertEqual(gcd(c*q-p, m), m//d)
        r, n = (c*q-p)//(m//d), d*q
        self.assertEqual(gcd(r, n), 1)
        self.assertEqual(gcd(n, m), d)
        # Both endpoints include a next stage with a sufficiently large digit.
        ends = list(columns(PREFIX+word+[7*m+1] + [2, 2, 1, 6, 3, 1, 2, 3]*6))[-2:]
        y = [transform(w, v) for v in ends]
        self.assertEqual((p, q) in columns(common_digits(*y)), d != 1)
        xi = [(c*b-a, m*b) for a, b in y]
        digits = list(common_digits(*xi))
        cols = list(columns(digits))
        j = cols.index((r, n))
        if d == 1:
            h = -cols[j-1][1] * pow(n, -1, m) % m
            self.assertEqual((h, digits[j+1]), (m-1, 2*m-2))
        else:
            self.assertGreaterEqual(digits[j+1], 7*m*m//(d*d)-2)

    def test_all_classes(self):
        for factors in (FACTORS, FACTORS+(29,)):
            m = prod(factors)
            seen = 0
            for parts in product((1, 2, 4), *((1, r) for r in factors[1:])):
                d = prod(parts)
                if d != 1 and (m//d) % BASE == 0:
                    self.assertEqual(d, 29)
                    continue
                for w in RAYS:
                    self.check_case(w, d, factors)
                seen += 1
            self.assertEqual(seen, 768 if m == BASE else 1535)


if __name__ == "__main__":
    main()
