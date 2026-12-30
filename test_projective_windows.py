"""Independent small-case comparisons for the optimized projective counts."""
import unittest
from collections import Counter, defaultdict
from random import Random

import oscillation
import projective_windows as pw


def direct_total(word, weights):
    total = 0
    for h, table in weights.items():
        lines = pw.directions(h, word)
        for t, cost in table.items():
            rows = defaultdict(Counter)
            for a, b in zip(lines, pw.directions(t, word)):
                rows[a][b] += 1
            def allowed(row):
                omitted = min(row.values()) if len(row) == 3*t//2 else 0
                return sum(row.values()) - omitted
            total += cost * max(map(allowed, rows.values()))
    return total


class ProjectiveTests(unittest.TestCase):
    def test_costs(self):
        sieve = pw.odd_sieve(pw.K)
        for p in range(5, pw.K, 2):
            if not sieve[p//2]:
                self.assertEqual(pw.cost(p), oscillation.cost(p), p)

    def test_batch_inverses(self):
        for q, p in [(3, 3), (25, 5), (81, 3), (121, 11), (8191, 8191)]:
            for word in ([1]*190, [q, q-1, q+1, 2**31-1]*16):
                self.assertEqual(pw.prime_power_labels(q, p, word),
                                 pw.directions(q, word))

    def test_refinements(self):
        rng = Random(487)
        weights = {h: {2: 11, 4: 17, 8: 31, 16: 43}
                   for h in (1, 3, 5, 7, 9, 15, 25, 27, 45, 105, 315, 1001)}
        words = [[digit]*n for digit in (1, 2, 3, 8, 15, 127)
                 for n in (1, 3, 6, 21, 142, 190)]
        words.extend([rng.randint(1, 10000) for _ in range(n)]
                     for n in (4, 50, 487))
        for word in words:
            with self.subTest(length=len(word), first=word[0]):
                self.assertEqual(pw.small_total(word, weights),
                                 direct_total(word, weights))


if __name__ == "__main__":
    unittest.main()
