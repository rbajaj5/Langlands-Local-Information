"""Cross-check the frame census by elementary matrix calculations."""
from array import array
from itertools import product
from math import prod
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory
from unittest import TestCase, main, skipUnless
from shutil import which

from frame_check import (MODS, RAYS, SIZE, character, decode, fourth,
                         line, obstruction, quadruples, signs)
from oscillation import convergents


def apply(matrix, x, y):
    a, b, c, d = matrix
    return a*x+b*y, c*x+d*y


def images(matrix):
    return tuple(tuple(line(*apply(matrix, *(w if p != 4 else (1, 3))), p)
                       for p in MODS) for w in RAYS)


class Frames(TestCase):
    def test_all_local_maps(self):
        # Directly compare fourth image and square classes for every SL and
        # determinant -1 matrix in the odd fields used by the search.
        for p in MODS[1:]:
            for mat in product(range(p), repeat=4):
                a, b, c, d = mat
                s = (a*d-b*c) % p
                if s not in (1, p-1):
                    continue
                x, y, z, t = [line(*apply(mat, *w), p) for w in RAYS]
                if p == 3:
                    self.assertTrue(x == y == t != z)
                else:
                    self.assertEqual(character(x, y, t if p == 5 else z, p),
                                     pow(s, (p-1)//2, p))
                    if p == 5:
                        self.assertEqual(x, z)
                    else:
                        self.assertEqual(fourth(x, y, z, p), t)

    def test_full_frames(self):
        m = prod(MODS)
        rng = Random(17)
        mat = (1, 0, 0, 1)
        for i in range(25):
            r = images(mat)
            self.assertIn(r, list(quadruples(r)))
            self.assertEqual(signs(r), {(-1)**i})
            if i < 4:
                inv = obstruction(r, (-1)**i)
                a, b, c, d = inv
                self.assertEqual((a*d-b*c-(-1)**i) % m, 0)
                e, f, g, h = mat
                composed = (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h)
                self.assertEqual(images(composed), images((1, 0, 0, 1)))
            a, b, c, d = mat
            digit = rng.randrange(1, m)
            mat = b, (a+digit*b) % m, d, (c+digit*d) % m

    @skipUnless(which("cc"), "C compiler unavailable")
    def test_scan(self):
        # Compare native first occurrences with exact unreduced integer columns.
        digits = convergents(1000)[0][1:]
        seen = {}
        x, y, u, v = 1, 0, 0, 1
        for i, digit in enumerate(digits, 1):
            x, y, u, v = u, v, x+digit*u, y+digit*v
            seen.setdefault(tuple(line(u, v, p) for p in MODS), i)
        with TemporaryDirectory() as tmp:
            binary = Path(tmp)/"frame_scan"
            run(["cc", "-std=c17", "-O2", str(Path(__file__).with_name("frame_scan.c")),
                 "-o", binary], check=True)
            stream = " ".join(map(str, digits)).encode()
            output = run([binary], input=stream, capture_output=True, check=True)
            first = array("I")
            first.frombytes(output.stdout)
            self.assertEqual(len(first), SIZE)
            self.assertEqual({decode(k): i for k, i in enumerate(first) if i}, seen)


if __name__ == "__main__":
    main()
