"""Verify the four altered contexts, cancellation and counterexample in PREFIX.md."""
from pathlib import Path
from shutil import which
from subprocess import check_output, run
from tempfile import TemporaryDirectory
from unittest import TestCase, main, skipUnless

from oscillation import convergents
from test_ultrafilter import columns


def frames(word, m):
    """Products of S(a) in row-major order, starting with I."""
    a, b, c, d = 1, 0, 0, 1
    for x in word:
        a, b, c, d = b, (a+x*b) % m, d, (c+x*d) % m
        yield a, b, c, d


def left(matrix, frame, m):
    a, b, c, d = matrix
    e, f, g, h = frame
    return tuple(x % m for x in (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h))


def contexts(m):
    q = m // 4
    c = q * (3*q % 4)
    return (((c-1, 2, 1, 2), (c, -1, 1, 0)),
            ((2, 2, 1, 2), (3, -1, 1, 0)),
            ((2, 3, 1, 2), (5, -2, 3, -1)),
            ((1,), (3, 2, 5, 3)))


class PrefixTests(TestCase):
    def test_columns(self):
        digits = convergents(500)[0]
        for m in (12, 60, 420, 446185740):
            original = list(frames(digits[1:], m))
            for row, (head, matrix) in enumerate(contexts(m)):
                word = head + tuple(digits[5:])
                for k, frame in enumerate(frames(word, m), 1):
                    if k == 1 and row != 3:
                        continue
                    index = k+3 if row == 3 else k
                    self.assertEqual(left(matrix, frame, m), original[index-1])

    def test_projective_collision(self):
        # Period boundaries give a nested suffix chain.
        for m, psi in ((12, 24), (60, 144)):
            period = (1, 2, 3)
            products = list(frames(period*(psi+1), m))[2::3]
            for j, (_, _, c, d) in enumerate(products):
                for i, (_, _, u, v) in enumerate(products[:j]):
                    if (c*v-d*u) % m == 0:
                        self.assertEqual(products[j-i-1][2], 0)
                        break
                else:
                    continue
                break
            else:
                self.fail("no projective collision")

    def test_reverse_traversal(self):
        m = 446185740
        digits = convergents(2000)[0]
        w = digits[1:]
        v = [(p % m, q % m) for p, q in columns(digits)]
        rev = [(-x-1) % m + 1 for x in reversed(w)]
        for end in (m, 2*m):
            path = list(frames(w + [m] + rev + [end], m))
            self.assertEqual(path[-1], (1, 0, 0, 1))
            self.assertEqual([(b, d) for _, b, _, d in path],
                             v[1:] + v[-2::-1] + [(1, 0), (0, 1)])

    @skipUnless(which("cc"), "requires a C compiler")
    def test_scan(self):
        a = convergents(1024)[0]
        # Add two overlapping contexts and a long match truncated at EOF.
        a.extend([1, 2, 3, 1, 2, 2, 3, 1] + a[5:17])
        with TemporaryDirectory() as directory:
            exe = str(Path(directory) / "scan")
            src = Path(__file__).with_name("prefix_scan.c")
            run(["cc", "-std=c17", str(src), "-o", exe], check=True)
            result = check_output([exe], input=" ".join(map(str, a[1:])),
                                  text=True).splitlines()
        expected = [f"length {len(a)-1}"]
        for m in (0, 12, 60, 420, 1021020, 19399380, 446185740):
            digits = [x % m for x in a] if m else a
            for r, (head, _) in enumerate(contexts(m)):
                if r == 0 and m == 0:
                    continue
                lengths = {}
                for j in range(5+len(head), len(a)):
                    if tuple(digits[j-len(head):j]) != head:
                        continue
                    t = 0
                    while j+t < len(a) and digits[j+t] == digits[5+t]:
                        t += 1
                    if t:
                        lengths[j] = t
                counts = [sum(t >= k for t in lengths.values()) for k in range(1, 7)]
                best = max(lengths.values(), default=0)
                ties = [j for j, t in lengths.items() if t == best]
                expected.append(f"M={m} row={r} lengths 1..6 " +
                                " ".join(map(str, counts)) +
                                f" max={best} first={min(ties, default=0)} ties={len(ties)}")
        self.assertEqual(result, expected)


if __name__ == "__main__":
    main()
