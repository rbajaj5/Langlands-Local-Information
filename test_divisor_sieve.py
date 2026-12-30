"""Direct continued fractions on small instances, independent of the C screen."""
from fractions import Fraction as F
from itertools import combinations
from math import gcd
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from divisor_sieve import event, inverse_term, mobius, shift, tails
from oscillation import convergents
from test_ultrafilter import columns, common_digits, transform
from ultrafilter_check import RAYS

DIGITS = convergents(700)[0]
ORIGINAL = list(columns(DIGITS))
STOP = 215


def expansion(endpoints):
    digits = list(common_digits(*endpoints))
    return digits, list(columns(digits))


def heights(endpoints, P, q):
    values = [F(b, q*abs(a*q-b*P)) for a, b in endpoints]
    return min(values), max(values)


def auxiliary(endpoints, c, K):
    return [(c*q-P, K*q) for P, q in endpoints]


class DivisorTests(unittest.TestCase):
    def test_direct_digits_and_inversion(self):
        # Compare every retained event with the CF of the auxiliary slope.
        seen = ambiguous = 0
        for row, ray in enumerate(RAYS):
            points = [transform(ray, pair) for pair in ORIGINAL]
            ends = points[-2:]
            X = points[STOP][1]
            for M, primes in ((4, (2,)), (12, (2, 3)), (60, (2, 3, 5))):
                c = shift(row, M)
                expected = 0
                for P, q in points[4:STOP+1]:
                    if (c*q-P) % M == 0:
                        lo, hi = heights(ends, P, q)
                        self.assertEqual(M*lo > 2*M+1, M*hi > 2*M+1)
                        expected += int(M*lo > 2*M+1)
                inverse = [0]*3
                for d, mu in mobius(primes):
                    K = M//d
                    other = auxiliary(ends, c, K)
                    digits, fractions = expansion(other)
                    self.assertGreater(fractions[-1][1], X)
                    actual = {}
                    for j, (R, N) in enumerate(fractions[:-1]):
                        if d*N > X or digits[j+1] < (2*M+1)*d-1:
                            continue
                        lo, hi = heights(other, R, N)
                        self.assertEqual(lo > (2*M+1)*d, hi > (2*M+1)*d)
                        actual[N] = (digits[j+1], lo > (2*M+1)*d)
                        seen += 1
                        ambiguous += int(digits[j+1] == (2*M+1)*d-1)
                    predicted = {}
                    for i in range(4, STOP+1):
                        P, q = points[i]
                        U, u = points[i-1]
                        delta = c*q-P
                        g = K//gcd(delta, K)
                        if d*g*q > X or DIGITS[i+1]+2 <= 2*(d*g)**2:
                            continue
                        B, rho = tails(DIGITS[1:], i, row)
                        result = event(M, d, delta % M, (c*u-U) % M, B, rho)
                        if result is None:
                            continue
                        weight, digit, exact = result
                        self.assertEqual(weight, d*g)
                        predicted[g*q] = (digit, exact)
                        # Restrict the inverse to b*d*N <= X.
                        counts = inverse_term(M, d, weight, digit, B, rho, X//(weight*q))
                        for j in range(3):
                            inverse[j] += mu*counts[1+mu*(j-1)]
                    self.assertEqual(predicted, actual)
                self.assertLessEqual(inverse[0], expected)
                self.assertEqual(inverse[1], expected)
                self.assertGreaterEqual(inverse[2], expected)
        self.assertGreater(seen, 100)
        self.assertGreater(ambiguous, 0)

    def test_common_denominators(self):
        for row, ray in enumerate(RAYS):
            ends = [transform(ray, point) for point in ORIGINAL[-2:]]
            _, main = expansion(ends)
            for M in (4, 12, 60, 420, 4620):
                c = shift(row, M)
                _, other = expansion(auxiliary(ends, c, M))
                successors = {q: n for (_, q), (_, n) in zip(other, other[1:])}
                self.assertGreater(other[-1][1], main[STOP][1])
                for i in range(1, STOP):
                    P, q = main[i]
                    if q <= 1:
                        continue
                    r = main[i+1][1]
                    good = (P-c*q) % M == 0
                    self.assertEqual(good, q in successors and
                                     F(1, r)+F(M, successors[q]) <= 1)
                    if q >= M:
                        self.assertEqual(good, q in successors)

    def test_forcing_clique(self):
        # Section 4. First certify using only positions and digits of xi_120.
        points = list(columns(convergents(2600)[0]))
        digits, fractions = expansion(auxiliary(points[-2:], 15, 120))
        indices = [166, 181, 610, 2404]
        self.assertEqual([digits[i+1] for i in indices], [582, 251, 452, 356])
        residues = []
        for i, j in combinations(indices, 2):
            prev, cur = 0, 1
            for digit in digits[i+2:j+1]:
                prev, cur = cur, (prev+digit*cur) % 60
            self.assertTrue(all(cur % b for b in (4, 3, 5)))
            residues.append(cur)
        self.assertEqual(residues, [34, 23, 41, 29, 1, 59])
        # Identify and cross-check the actual return only afterwards.
        found = []
        for i in indices:
            R, N = fractions[i]
            self.assertGreater(N, 120)
            g = gcd(N, 120)
            P, q = (15*N-120*R)//g, N//g
            if (15*q-P) % 60 == 0:
                found.append(points.index((P, q)))
        self.assertEqual(found, [169])

    def test_scaled_digits(self):
        checked = 0
        for row, ray in enumerate(RAYS):
            ends = [transform(ray, point) for point in ORIGINAL[-2:]]
            L = 60*12
            c = shift(row, 60)
            digits, main = expansion(auxiliary(ends, c, L))
            for b in (8, 9, 5):
                other, pairs = expansion(auxiliary(ends, c, L//b))
                index = {pair: j for j, pair in enumerate(pairs[:-1])}
                for j in range(1, STOP):
                    R, N = main[j]
                    if N <= L or N % b:
                        continue
                    s = main[j-1][1]
                    h = index[R, N//b]
                    self.assertEqual(pairs[h-1][1], s % (N//b))
                    # Fractional part of the complete quotient contributes 0..b-1.
                    base = b*digits[j+1]+b*s//N
                    self.assertTrue(base <= other[h+1] < base+b)
                    bounds = heights(auxiliary(ends, c, L), R, N)
                    for H in bounds:
                        self.assertEqual(other[h+1], int(b*(H-F(s, N)))+b*s//N)
                    checked += 1
        self.assertGreater(checked, 50)

    @unittest.skipUnless(shutil.which("cc"), "needs a C17 compiler")
    def test_screen(self):
        # Large digits exercise the nonunit branches as well as the small ones.
        a = DIGITS[1:]+[1, 2, 4294967295, 7, 6, 101, 999999999]*300
        mod = 446185740
        ref = []
        points = list(columns([0]+a))
        for i, ((r, s), (x, y)) in enumerate(zip(points, points[1:]), 1):
            if i >= len(a):
                break
            if i < 4:
                continue
            for row, ray in enumerate(RAYS):
                P, q = transform(ray, (x, y))
                M = 4*255255
                g = M//gcd(M, shift(row, M)*q-P)
                if a[i]+2 > 2*g*g:
                    ref.append((i, r % mod, s % mod, x % mod, y % mod))
                    break
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp)/"screen"
            source = Path(__file__).with_name("divisor_scan.c")
            subprocess.run(["cc", "-std=c17", "-pedantic-errors", str(source), "-o", str(exe)],
                           check=True)
            result = subprocess.run([str(exe)], input=" ".join(map(str, a))+"\n",
                                    text=True, capture_output=True, check=True)
            lines = result.stdout.splitlines()
            self.assertEqual(lines.pop(), f"end {len(a)}")
            self.assertTrue(ref)
            self.assertEqual([tuple(map(int, s.split())) for s in lines], ref)


if __name__ == "__main__":
    unittest.main()
