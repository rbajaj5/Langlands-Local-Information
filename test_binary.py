"""Finite checks for BINARY.md. No infinite recurrence is assumed."""
from fractions import Fraction as F
from math import gcd
import unittest


I = (1, 0, 0, 1)
S = (0, 1, 1, 1)
T = (0, 1, 1, 2)
TARGETS = ((0, 1), (3, 1), (5, 3), (3, 5))


def multiply(left, right, m):
    a, b, c, d = left
    x, y, z, w = right
    return ((a*x + b*z) % m, (a*y + b*w) % m,
            (c*x + d*z) % m, (c*y + d*w) % m)


def power(matrix, exponent, m):
    result = I
    for _ in range(exponent):
        result = multiply(result, matrix, m)
    return result


def digits(p, d):
    """Canonical digits after zero for a rational in (0,1)."""
    word = []
    while p:
        word.append(d // p)
        p, d = d % p, p
    return tuple(word)


class BinaryTests(unittest.TestCase):
    def test_translations(self):
        a = multiply(T, power(S, 9, 89), 89)
        self.assertEqual(power(S, 11, 89), (55, 0, 0, 55))
        self.assertEqual(a, (34, 55, 0, 55))
        self.assertEqual(power(a, 2, 89), (88, 0, 0, 88))
        for start in (I, a):
            for j in range(11):
                _, x, _, y = multiply(start, power(S, j, 89), 89)
                for u, v in TARGETS:
                    self.assertNotEqual(((x + 6*y)*v - y*u) % 89, 0)

    def test_binary_group(self):
        for m, psi in ((4, 6), (12, 24), (15, 24)):
            units = [u for u in range(m) if gcd(u, m) == 1]
            seen, stack, lines = {I}, [I], set()
            while stack:
                f = stack.pop()
                _, x, _, y = f
                lines.add(min((u*x % m, u*y % m) for u in units))
                for step in (S, T):
                    g = multiply(f, step, m)
                    if g not in seen:
                        stack.append(g)
                        seen.add(g)
            self.assertEqual(len(lines), psi)
            self.assertLessEqual(2*len(seen), 4*m**3)
            self.assertIn((1, 1, 0, 1), seen)
            self.assertIn((1, 0, 1, 1), seen)

    def test_disjoint_cylinders(self):
        # Small boxes exercise the determinant and cylinder estimates only.
        m, words = 12, set()
        for b in (12, 24, 48):
            for d in range(b+1, 2*b+1):
                for p in range(1, b+1):
                    if (p-3*d) % m or gcd(p, d) != 1:
                        continue
                    w = digits(p, d)
                    self.assertGreaterEqual(w[-1], 2)
                    self.assertGreaterEqual(d*d, 2**len(w))
                    self.assertFalse(any(w[:i] in words for i in range(1, len(w)+1)))
                    words.add(w)
                    frame = I
                    for a in w:
                        frame = multiply(frame, (0, 1, 1, a), d+1)
                    p0, p1, d0, d1 = frame
                    self.assertEqual((p1, d1), (p, d))
                    for s in (F(0), F(2, 3), F(1)):
                        mass = (1+s) / ((d+s*p)*(d+d0+s*(p+p0)))
                        self.assertGreaterEqual(mass, F(4, 27*b*b))
        self.assertGreater(len(words), 30)

    def test_constants(self):
        self.assertLess(sum(F(1, d*d) for d in range(2, 11)) + F(1, 10), F(65, 100))
        self.assertGreater((1 - F(4, 3072))/54, F(56, 3072))
