"""Exact checks of small orders and endpoints in PADE.md."""
from fractions import Fraction as F
from math import comb
from unittest import TestCase, main


def valuation(x):
    def twos(n):
        return (n & -n).bit_length() - 1

    if not x:
        raise ValueError("zero has no finite valuation")
    return twos(abs(x.numerator)) - twos(x.denominator)


def polynomials(n):
    h = [F(0)]
    for j in range(1, n + 1):
        h.append(h[-1] + F(1, j))
    q = [comb(n, j)**2 for j in range(n + 1)]
    p = [2*b*(h[j] - h[n-j]) for j, b in enumerate(q)]
    return p, q


def pade(n, x):
    p, q = polynomials(n)
    return sum(a*x**j for j, a in enumerate(p)) / sum(b*x**j for j, b in enumerate(q))


def taylor(n, d):
    return sum(F(1, k*d**k) for k in range(1, 2*n, 2))


def endpoints(n, d):
    s = taylor(n, d)
    b = F(1, (2*n+1)*d**(2*n+1))
    return s+b, s+b/(1-F(1, d*d))


class PadeTests(TestCase):
    def test_pade_order(self):
        def shift(poly, k):
            return sum(c*comb(j, k) for j, c in enumerate(poly))

        for n in range(1, 13):
            p, q = polynomials(n)
            for k in range(2*n+2):
                term = sum(shift(q, k-i)*F((-1)**(i+1), i) for i in range(1, k+1))
                self.assertEqual(term == shift(p, k), k <= 2*n)

    def test_valuations(self):
        self.assertEqual([pade(n, 3) for n in (1, 2, 3)], [1, F(12, 11), F(56, 51)])
        self.assertEqual([pade(n, 2) for n in (2, 3)], [F(9, 13), F(131, 189)])
        for n in range(1, 65):
            q3 = sum(b*3**j for j, b in enumerate(polynomials(n)[1]))
            self.assertEqual(valuation(q3), n.bit_count() + n % 2)
            self.assertEqual(valuation(pade(n, 3)), {1: 0, 3: 3}.get(n, 2))
            self.assertEqual(valuation(pade(n, 2)), 2 - n.bit_length())

    def test_transforms(self):
        for odd in (1, 3, 15, 105):
            c = odd * (3*odd % 4)
            rows = [(F(3**c, 2), 3), (F(27, 2), 3),
                    (F(243, 8), F(9, 2)), (F(32, 27), F(4, 3))]
            for n in range(1, 17):
                for x, y in rows:
                    approx = pade(n, x) / (4*odd*pade(n, y))
                    self.assertLess(valuation(approx), 0)
                    if y != 3:
                        self.assertEqual(valuation(approx), -2)

    def test_taylor(self):
        theta_upper = endpoints(64, 3)[1] / endpoints(64, 2)[0]
        for n in range(1, 33):
            ratio = taylor(n, 3) / taylor(n, 2)
            bound = F(1, 8*(2*n+1)*4**n)
            self.assertGreaterEqual(valuation(ratio), 2*n-1)
            self.assertGreater(ratio - theta_upper, bound)
            if n <= 4:
                self.assertEqual(ratio.denominator, [3, 351, 21303, 5379291][n-1])
            if n >= 2:
                self.assertGreater(bound * ratio.denominator**2, 1)


if __name__ == "__main__":
    main()
