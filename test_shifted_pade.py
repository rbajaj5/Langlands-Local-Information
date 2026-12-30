"""Exact tests of the mixed-order construction in SHIFTED_PADE.md."""
from fractions import Fraction as F
from math import gcd
from unittest import TestCase, main

from test_pade import endpoints, pade, polynomials


ROWS = ((2, 3), (2, 3), (3, F(9, 2)), (2, F(4, 3)))
MODULI = (12, 60, 420, 4620, 60060, 1021020, 19399380, 446185740)


def samples(m, n):
    odd = m // 4
    r = F(12*m, 27*m+1)
    a, b = pade(n, r), pade(n-1, r)
    values = {x: pade(n, x*r) for x in (2, 3, F(9, 2), F(4, 3))}
    for row, (x, y) in enumerate(ROWS):
        c = (3*odd % 4)*odd if row == 0 else 3
        weight = F(c, 3*m+1)
        numerator = values[x] - a - weight*(b-a)
        denominator = values[y] - b
        yield c, numerator/denominator, b-a


def y_bounds():
    lo = endpoints(160, 3)[0] / endpoints(160, 2)[1]
    hi = endpoints(160, 3)[1] / endpoints(160, 2)[0]
    return ((lo, hi), (lo, hi), (1/(2-lo), 1/(2-hi)),
            (hi/(2*hi-1), lo/(2*lo-1)))


class ShiftedPadeTests(TestCase):
    def test_local_estimate(self):
        h = F(0)
        for n in range(1, 36):
            h += F(1, n)
            for x in (F(4, 7), F(8, 3), F(9, 2), F(25, 6), F(7, 11)):
                z = (pade(n, x) + 2*h) / (2*x)
                self.assertEqual(gcd(z.denominator, x.numerator), 1)

    def test_exact_step(self):
        for m in (12, MODULI[-1]):
            r = F(12*m, 27*m+1)
            previous = F(1)
            for n in range(1, 33):
                current = sum(b*r**j for j, b in enumerate(polynomials(n)[1]))
                self.assertEqual(pade(n-1, r) - pade(n, r),
                                 2*(1-r)**(2*n-1)/(n*current*previous))
                previous = current

    def test_congruences_and_real_errors(self):
        bounds = y_bounds()
        heights = []
        for m in MODULI:
            for n in range(2, 33):
                for (c, value, step), (lo, hi) in zip(samples(m, n), bounds):
                    p, q = value.as_integer_ratio()
                    self.assertEqual(gcd(q, m), 1)
                    self.assertEqual((p-c*q) % m, 0)
                    self.assertEqual(((3*m+1)*p-c*q) % (m*(27*m+1)), 0)
                    self.assertGreater(q, 2*m)
                    self.assertGreater(step, F(2, n*5**(2*n-1)))
                    self.assertGreater(value-hi, step/12)
                    self.assertLess(value-lo, 20*step)
                    heights.append((q*q*step, m, n, c, q))
        self.assertEqual(len(heights), 992)
        height, m, n, c, q = min(heights)
        self.assertEqual((m, n, c, q), (12, 2, 3, 7977080439413302019))
        self.assertTrue(2**120 < height < 2**121)


if __name__ == "__main__":
    main()
