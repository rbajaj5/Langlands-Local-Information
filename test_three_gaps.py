"""Independent integer checks for THREE_GAPS.md."""
from bisect import bisect_left
from collections import Counter
from fractions import Fraction as F
from itertools import groupby
from unittest import TestCase, main

from oscillation import convergents
from test_ultrafilter import columns, common_digits


def gaps(limit):
    """Largest multiplicative spacing after each insertion, without logarithms."""
    points = [F(1), F(3)]
    counts = Counter({F(3): 1})
    x = F(1)
    yield F(3)
    for _ in range(1, limit):
        x *= 2
        if x > 3:
            x /= 3
        i = bisect_left(points, x)
        lo, hi = points[i-1], points[i]
        old = hi / lo
        counts[old] -= 1
        if not counts[old]:
            del counts[old]
        counts[x / lo] += 1
        counts[hi / x] += 1
        points.insert(i, x)
        yield max(counts)


def power_error(p, q):
    """3 raised to the power abs(q*theta-p)."""
    z = F(2**q, 3**p)
    return max(z, 1/z)


class GapTests(TestCase):
    def test_sorted_powers(self):
        a = convergents(15)[0]
        v = list(columns(a))
        limit = 1800
        observed = [(value, len(list(block))) for value, block in groupby(gaps(limit))]
        predicted = [(F(3), 1), (F(2), 1)]
        selected = []
        for n in range(2, len(a)-1):
            q0, q = v[n-1][1], v[n][1]
            if q+q0 > limit:
                break
            prev, cur = power_error(*v[n-1]), power_error(*v[n])
            for t in range(1, a[n+1]+1):
                start = t*q+q0
                if start > limit:
                    break
                predicted.append((prev / cur**(t-1), min(q, limit+1-start)))
                if a[n+1] == 1:
                    selected.append((start, prev, cur))
        self.assertEqual(observed, predicted)
        kept = []
        start = 3
        # Discard the truncated final plateau and any decision depending on it.
        for (d, w), (d1, w1) in zip(observed[2:-2], observed[3:-1]):
            if 2*w > start and w1 > w:
                kept.append((start, d, d1))
            start += w
        self.assertEqual(kept, selected)
        self.assertEqual([start for start, _, _ in kept], [3, 84])

    def test_finite_record(self):
        # The two local digit strings are inputs from the certified scan.
        def interval(digits):
            (r, s), (p, q) = list(columns([0] + digits))[-2:]
            return sorted((F(p, q), F(p+r, q+s)))

        a, b = interval([1, 2, 3, 1, 5, 2, 23, 10, 11, 1, 12, 1])
        c, d = interval([1] + convergents(20)[0][5:16])
        f, g = interval([3, 1, 2, 5, 1, 1, 21, 7, 1, 5, 1, 1])
        self.assertTrue(F(2125, 10**11) < a-d < b-c < F(2126, 10**11))
        self.assertTrue(F(44027250, 10**8) < 1/(2+g) < 1/(2+f) < F(44027251, 10**8))

    def test_ratio_digits(self):
        a = convergents(200)[0]
        v = list(columns(a))
        bounds = v[-2:]
        y = list(common_digits(*[(2*q-3*p, 5*p-3*q) for p, q in bounds]))
        self.assertEqual(y[:50], [0, 1] + a[5:53])
        for n in range(2, 120):
            p, q = v[n]
            r, s = v[n-1]
            ratio = [(abs(q*u-p*w), abs(s*u-r*w)) for u, w in bounds]
            actual = list(common_digits(*ratio))
            self.assertEqual(actual[:41], [0] + a[n+1:n+41])
            self.assertEqual(actual[1] == 1, q+s < 2*q and v[n+1][1] == q+s)


if __name__ == '__main__':
    main()
