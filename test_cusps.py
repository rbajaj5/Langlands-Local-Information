"""Exact checks of the four fixed slopes in CUSPS.md."""
from pathlib import Path
from shutil import which
from subprocess import run
from tempfile import TemporaryDirectory
from unittest import TestCase, main, skipUnless

from oscillation import convergents
from test_ultrafilter import columns, common_digits
from ultrafilter_check import RAYS


def original_hits(points, Q):
    for i, (l, m) in enumerate(points):
        for a, b in RAYS:
            if (l+m) % 4 == 0 and (l*b-m*a) % Q == 0:
                yield i, f"({a},{b})"


class CuspTests(TestCase):
    def test_three_unimodular_maps(self):
        points = list(columns(convergents(768)[0]))
        for offset, transform in (
            (0, lambda l, m: (m, 3*m-l)),
            (0, lambda l, m: (2*m-l, 5*m-3*l)),
            (3, lambda l, m: (2*l-m, 5*l-3*m)),
        ):
            out = list(columns(common_digits(*[transform(*z) for z in points[-2:]])))
            self.assertGreater(len(out), 750)
            self.assertEqual(out[0][1], 1)
            for j in range(0 if offset else 1, len(out)):
                self.assertEqual(out[j], transform(*points[j+offset]))

    def test_first_slope(self):
        points = list(columns(convergents(768)[0]))
        digits = list(common_digits(*[(3*l-m, 4*l) for l, m in points[-2:]]))
        aux = list(columns(digits))
        self.assertGreater(len(aux), 700)
        cutoff = min(aux[-1][1], points[-2][0])
        thresholds = set()
        for Q in (3, 15, 105):
            expected = {(l, m) for l, m in points[1:-2]
                        if (l+m) % 4 == l % Q == 0 and l < cutoff}
            found = set()
            for j, (r, q) in enumerate(aux[:-1]):
                if not q % 2 or q % Q or q >= cutoff:
                    continue
                s, t = aux[j-1][1], aux[j+1][1]
                bound = 4+q*t % 4
                self.assertEqual(t > bound*q, digits[j+1] >= 4+(-s*q % 4))
                if t > bound*q:
                    thresholds.add(bound)
                    found.add((q, 3*q-4*r))
            self.assertEqual(found, expected)
            self.assertTrue(found)
        self.assertEqual(thresholds, {4, 5, 6, 7})

    @skipUnless(which("cc"), "Needs a C17 compiler")
    def test_stream(self):
        digits = convergents(512)[0]
        with TemporaryDirectory() as tmp:
            exe = Path(tmp)/"scan"
            run(["cc", "-std=c17", "-DODD_PRODUCT=3",
                 Path(__file__).with_name("cusp_scan.c"), "-o", exe], check=True)
            data = " ".join(map(str, digits[1:]))
            output = run([exe], input=data, capture_output=True, text=True, check=True)
            rows = [line.split() for line in output.stdout.splitlines()[1:-1]]
            self.assertCountEqual([(int(row[0]), row[1]) for row in rows],
                                  original_hits(columns(digits), 3))
            # The prefix ending exactly at this return lacks the next output
            # digit. The scan must refuse to report a complete count.
            result = run([exe], input=" ".join(map(str, digits[1:54])),
                         capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            # Residual matrix [[9,2],[2,0]] immediately before the last
            # digit. The first value reproduces the large entry at 47089149.
            for x in (275537802, 333333333, 333333334):
                result = run([exe], input=f"1 1 1 2 1 4 {x}",
                             capture_output=True, text=True)
                self.assertEqual(result.returncode == 0, 9*x+2 <= 3000000000)


if __name__ == "__main__":
    main()
