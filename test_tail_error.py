"""Check the arithmetic return test without relying on a long prefix."""
from fractions import Fraction as F
from io import BytesIO
from math import gcd
from pathlib import Path
from shutil import which
from subprocess import run
from tempfile import TemporaryDirectory
from unittest import TestCase, main, skipUnless

from oscillation import convergents
from tail_error import WINDOW, cylinder, error, floor_exponent, read_digits, search
from test_ultrafilter import columns


def signed_error(x, q, sign):
    p = int(q*x) + int(sign == -1)
    if gcd(p, q) != 1:
        return None
    c = (-sign * pow(p, -1, q)) % q
    return (q+c*x)*sign*(q*x-p)-x


class ArithmeticTests(TestCase):
    def test_inverse_test(self):
        b = [1] + convergents(80)[0][5:]
        self.assertEqual(self.check_rounding(b), {})
        # Two immediate repeated blocks exercise both signs at small q.
        both = self.check_rounding([1, 2, 3]*3 + b)
        self.assertEqual({sign for q, sign in both}, {-1, 1})

    def check_rounding(self, b):
        x = cylinder(b, finite=True)[0]
        expected = {}
        for k, (p, q) in enumerate(columns([0]+b)):
            if q > 50000:
                break
            if q < 2:
                continue
            t = cylinder(b[k:], finite=True)[0]
            r = cylinder(b[:k][::-1], finite=True)[0]
            value = (t-x)/(1+r*t)
            sign = (-1)**k
            self.assertEqual(signed_error(x, q, sign), value)
            if abs(value) < F(1, 10):
                expected[q, sign] = value
        # Exhaust both rounding directions, not just ordinary convergents.
        found = {}
        for q in range(2, 50001):
            for sign in (1, -1):
                e = signed_error(x, q, sign)
                if e is not None and abs(e) < F(1, 10):
                    found[q, sign] = e
        self.assertEqual(found, expected)
        return found

    def test_minimum_against_all_shifts(self):
        b = [1] + convergents(310)[0][5:]
        for parity in (0, 1):
            if len(b) % 2 != parity:
                b.append(4)
            b.extend(b[:11] + [3]*77)
        x = cylinder(b, finite=True)[0]
        direct = [[], []]
        for k, (p, q) in enumerate(columns([0]+b)):
            if 2 <= k <= len(b)-WINDOW:
                direct[k % 2].append((abs(signed_error(x, q, (-1)**k)), k))
                self.assertLessEqual(2**floor_exponent(b, k), q)
        for parity, count, shift, lo, hi in search(b):
            minimum, k = min(direct[parity])
            self.assertEqual(k, shift)
            self.assertLessEqual(lo, minimum)
            self.assertLessEqual(minimum, hi)

    def test_interval_and_input(self):
        x = (F(1, 2), F(2, 3))
        self.assertEqual(error(x, x, x)[0], 0)
        a = convergents(200)[0]
        stream = BytesIO((" ".join(map(str, a[1:]))+"\n").encode())
        self.assertEqual(list(read_digits(stream)), [1]+a[5:])
        with self.assertRaises(ValueError):
            read_digits(BytesIO(b"1 1 1 2 0 3"))

    def test_three_logarithms(self):
        for powers, want in [((7, 5, 3), 2), ((11, 8, 5), 3)]:
            value = 1
            for m, r, power in zip((31, 49, 161), (9, 11, 14), powers):
                self.assertGreater(m*m, 2**r)
                value *= F(m+1, m-1)**power
            self.assertEqual(value, want)

    @skipUnless(which("cc"), "requires cc and GMP")
    def test_generator(self):
        with TemporaryDirectory() as directory:
            exe = Path(directory)/"digits"
            src = Path(__file__).with_name("certified_cf.c")
            check = run(["cc", "-x", "c", "-", "-lgmp", "-o", exe],
                        input="#include <gmp.h>\nint main(void){return 0;}",
                        capture_output=True, text=True)
            if check.returncode:
                self.skipTest("requires GMP development files")
            run(["cc", "-std=c17", str(src), "-lgmp", "-o", exe], check=True)
            a = convergents(2048)[0]
            for n in (1, 127, 128, 129, 2048):
                proc = run([exe, str(n)], capture_output=True, check=True)
                self.assertEqual(list(map(int, proc.stdout.split())), a[1:n+1])


if __name__ == "__main__":
    main()
