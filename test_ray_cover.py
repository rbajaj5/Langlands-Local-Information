"""Independent small checks of the exact projective-cover calculation."""
from math import gcd, prod
from pathlib import Path
from random import Random
from shutil import which
from subprocess import run
from tempfile import TemporaryDirectory
import unittest

from oscillation import convergents
from ray_cover import Event, PRIMES, check_certificate, lift, necessary, read_events, statistics
from test_ultrafilter import columns, common_digits, transform
from ultrafilter_check import RAYS


def direct(ends, row, M):
    Q = M//4
    c = Q*((3*Q) % 4) if row == 0 else 3
    images = [transform(RAYS[row], point) for point in ends]
    digits = list(common_digits(*[(c*q-P, M*q) for P, q in images]))
    fractions = list(columns(digits))
    result = []
    for i in range(2, len(digits)-1):
        if digits[i+1] >= M:
            v = fractions[i-1]+fractions[i]
            result.append(Event(i, digits[i+1], *(t % M for t in v)))
    return len(digits), result


def brute(events, M):
    """Exhaust all primitive functionals, including unit multiples."""
    full = [e for e in events if e.a >= 2*M-1]
    rows = [(u, v) for u in range(M) for v in range(M) if gcd(u, v, M) == 1]
    result = []
    for sample in (full, events):
        passes = [[e.i for e in sample if e.passes(u, v, M)] for u, v in rows]
        m = min(map(len, passes))
        result += [m, max(p[0] for p in passes) if m else None]
    return tuple(result)


class CoverTests(unittest.TestCase):
    def test_size_and_small_certificate(self):
        self.assertEqual([necessary(PRIMES[:i]) for i in range(1, 8)], [2, 3, 5, 7, 9, 12, 15])
        self.assertEqual(necessary(PRIMES+(19,)), 17)
        ends = list(columns(convergents(900)[0]))[-2:]
        _, events = direct(ends, 0, 60)
        sample = [e for e in events if e.i in (93, 156, 171, 456, 606)]
        self.assertEqual([e.a for e in sample], [159, 1165, 503, 144, 225])
        self.assertEqual(check_certificate(sample, (2, 3, 5)), 72)
        self.assertEqual(statistics(sample, (2, 3, 5))[:4], (1, 606, 1, 606))

    def test_interval_and_lifts(self):
        # Projective functionals represented once up to scaling.
        M = 60
        seen = set()
        for a in range(3):
            for b in range(4):
                for c in range(6):
                    for u, v in lift([a, b, c], (2, 3, 5)):
                        self.assertEqual(gcd(u, v, M), 1)
                        seen.add(tuple(j for j in range(M*M) if (u*(j//M)+v*(j%M)) % M == 0))
        self.assertEqual(len(seen), 144)
        for digit in (59, 60, 61, 118, 119, 453):
            e = Event(2, digit, 1, 2, 3, 7)
            for u in range(M):
                for v in range(M):
                    if gcd(u, v, M) == 1:
                        covered = any((u*(1+3*h)+v*(2+7*h)) % M == 0
                                      for h in range(min(M, digit-M+1)))
                        self.assertEqual(e.passes(u, v, M), covered)

    def test_minima_against_brute_force(self):
        rng = Random(42)
        for primes in [(2,), (2, 3), (2, 3, 5)]:
            M = 2*prod(primes)
            events = []
            x, y, r, n = 1, 0, 0, 1
            for i in range(51):
                a = rng.randrange(M, 3*M)
                if i >= 2:
                    events.append(Event(i, a, x, y, r, n))
                x, y, r, n = r, n, (x+a*r) % M, (y+a*n) % M
            for count in (0, 2, 9, len(events)):
                self.assertEqual(statistics(events[:count], primes)[:4],
                                 brute(events[:count], M))

    @unittest.skipUnless(which("cc"), "needs a C17 compiler")
    def test_stream_against_endpoints(self):
        with TemporaryDirectory() as tmp:
            exe = Path(tmp)/"stream"
            path = Path(tmp)/"events"
            run(["cc", "-O2", "-std=c17", "-Wall", "-Wextra", "-pedantic-errors",
                 str(Path(__file__).with_name("ray_stream.c")), "-o", str(exe)], check=True)
            for digits in [convergents(1500)[0], [0, 1, 1, 1, 2]+[1, 1, 2, 7, 4, 1234567]*30]:
                # Endpoints at t=infinity and 1 of the final prefix cylinder.
                prev, last = list(columns(digits))[-2:]
                ends = (last, tuple(x+y for x, y in zip(prev, last)))
                for z, M in [(5, 60), (13, 60060), (17, 1021020), (19, 19399380)]:
                    data = " ".join(map(str, digits[1:]))+"\n"
                    out = run([str(exe), str(z)], input=data, text=True, capture_output=True, check=True)
                    path.write_text(out.stdout)
                    length, emitted, rows = read_events(path, M)
                    self.assertEqual(length, len(digits)-1)
                    for row in range(4):
                        self.assertEqual((emitted[row], rows[row]), direct(ends, row, M))
            for bad in ("", "1 1 1", "1 1 1 3", "1 1 1 2 0", "1 1 1 2 18446744073709551615"):
                self.assertNotEqual(run([str(exe), "17"], input=bad, text=True,
                                        capture_output=True).returncode, 0)


if __name__ == "__main__":
    unittest.main()
