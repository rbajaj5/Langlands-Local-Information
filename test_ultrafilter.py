"""Exact tests of the two constructions in ULTRAFILTER.md."""
from math import gcd, prod
from unittest import TestCase, main

from digit_witness import witness
from oscillation import convergents
from ultrafilter_check import RAYS


def columns(digits):
    x, y, u, v = 0, 1, 1, 0
    for a in digits:
        x, y, u, v = u, v, x+a*u, y+a*v
        yield u, v


def common_digits(left, right):
    """Digits certified by both rational endpoints of an interval."""
    a, b = left
    c, d = right
    while b and d:
        j, r = divmod(a, b)
        k, s = divmod(c, d)
        if j != k:
            return
        yield j
        a, b, c, d = b, r, d, s


def transform(w, column):
    a, b = column
    if w == (5, 3):
        return b, 2*b-a
    if w == (3, 5):
        return a, 2*a-b
    return a, b


def det(x, y):
    return x[0]*y[1]-x[1]*y[0]


def crt(conditions):
    modulus = prod(d for d, _ in conditions)
    a = sum(v*(modulus//d)*pow(modulus//d, -1, d) for d, v in conditions)
    return a % modulus or modulus


class ReturnTests(TestCase):
    def test_threshold(self):
        # Two adjacent convergents enclose the actual irrational.
        theta = convergents(768)[0]
        original = list(columns(theta))
        for w in RAYS:
            indices = {transform(w, z): i for i, z in enumerate(original)}
            endpoints = [transform(w, z) for z in original[-2:]]
            image = list(columns(common_digits(*endpoints)))
            self.assertGreater(len(image), 750)
            for Q in (1, 3, 15, 105, 1155, 15015):
                M = 4*Q
                c = crt([(4, 3), (Q, 0)]) if w == (0, 1) else 3
                digits = list(common_digits(*[(c*q-p, M*q) for p, q in endpoints]))
                xi = list(columns(digits))
                self.assertGreater(len(xi), 500)
                stop = min(xi[-1][1], image[-1][1])
                actual = {transform(w, z) for z in original[1:-2]
                          if sum(z) % 4 == 0 and det(z, w) % Q == 0
                          and 1 < transform(w, z)[1] < stop}
                direct = {(p, q) for p, q in image if 1 < q < stop and (p-c*q) % M == 0}
                predicted = set()
                for j, (r, q) in enumerate(xi[:-1]):
                    if q <= 1 or q >= stop or gcd(q, M) != 1:
                        continue
                    s = xi[j-1][1]
                    h = -s*pow(q, -1, M) % M
                    if digits[j+1] >= M+h:
                        point = (c*q-M*r, q)
                        predicted.add(point)
                        self.assertEqual(witness(theta[1:], indices[point], w, M),
                                         (h, digits[j+1]))
                self.assertEqual(actual, direct)
                self.assertEqual(direct, predicted)
                if Q <= 15:
                    self.assertTrue(actual)

    def test_local_without_joint(self):
        primes = (3, 5, 7, 11, 13, 17)
        m = 4*prod(primes)**3
        x, y = (0, 1), (1, 3)
        steps = 0
        for _ in range(3):
            for q in primes:
                r = 5 if q == 3 else 3
                for e in (1, 2, 3):
                    d = q**e
                    lines = [(j, 1) for j in range(d)]
                    lines += [(1, j) for j in range(0, d, q)]
                    for t in lines:
                        goals = [(q, d, t), (r, r, (1, 1))]
                        a = crt([(4, 0)] + [(p, int(det(x, w) % p == 0))
                                            for p, _, w in goals])
                        x = tuple((u+a*v) % m for u, v in zip(x, y))
                        b = crt([(4, 0)] + [(k, -det(y, w)*pow(det(x, w), -1, k))
                                            for _, k, w in goals])
                        y = tuple((v+b*u) % m for u, v in zip(x, y))
                        self.assertEqual(det(x, y) % m, m-1)
                        self.assertNotEqual(sum(x) % 4, 0)
                        self.assertEqual(sum(y) % 4, 0)
                        self.assertEqual(det(y, t) % d, 0)
                        self.assertTrue(all(det(y, w) % r for w in RAYS))
                        steps += 1
        self.assertEqual(steps, 3*sum(q**e+q**(e-1) for q in primes for e in (1, 2, 3)))


if __name__ == "__main__":
    main()
