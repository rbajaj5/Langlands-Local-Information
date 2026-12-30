"""Check every candidate by independently enclosing all four xi slopes."""
from math import gcd
from unittest import TestCase, main

from endpoint_scan import scan
from oscillation import convergents
from test_ultrafilter import columns, common_digits, transform
from ultrafilter_check import RAYS


class EndpointTests(TestCase):
    def test_candidates(self):
        a = convergents(1024)[0]
        v = list(columns(a))
        stop = 512
        rows = list(scan(a[1:], stop, (3, 15)))
        self.assertTrue(any(t > 1 for i, t, *_ in rows))
        self.assertTrue(any(t == 1 < a[i+1]-1 for i, t, *_ in rows))
        for w in RAYS:
            for M in (12, 60):
                endpoints = [transform(w, z) for z in v[-2:]]
                c = M//4 * (3*(M//4) % 4) if w == (0, 1) else 3
                digits = list(common_digits(*[(c*q-p, M*q) for p, q in endpoints]))
                xi = list(columns(digits))
                bound = transform(w, v[stop])[1]
                self.assertGreater(xi[-1][1], bound)
                expected = []
                for j, (r, q) in enumerate(xi[:-1]):
                    if 1 < q <= bound and gcd(q, M) == 1 and digits[j+1] >= M:
                        h = -xi[j-1][1]*pow(q, -1, M) % M
                        expected.append(((c*q-M*r, q), h, digits[j+1]))
                found = []
                for i, t, ray, m, h, d in rows:
                    if ray == w and m == M:
                        z = v[i] if t == 0 else tuple(t*b+u for b, u in zip(v[i], v[i-1]))
                        found.append((transform(w, z), h, d))
                self.assertEqual(found, expected)


    def test_triple_bound(self):
        a = convergents(4096)[0]
        rows = list(scan(a[1:], 3990, (15, 105)))
        seen = 0
        for i, t, ray, m, h, digit in rows:
            if not t or 2*digit < 3*m:
                continue
            seen += 1
            j = 2*m-digit
            self.assertTrue(2 <= j <= m//2)
            self.assertEqual((t, a[i+1]), (1, 2))
            self.assertGreaterEqual(min(a[i], a[i+2]), m//(j-1)-1)
        self.assertGreater(seen, 0)

    def test_scale_count(self):
        # Pull back every large digit over a complete denominator range.
        a = convergents(1500)[0]
        v = list(columns(a))
        checked = [0, 0]
        for w in RAYS:
            endpoints = [transform(w, z) for z in v[-2:]]
            orig = list(common_digits(*endpoints))
            for m in (12, 60):
                c = m//4 * (3*(m//4) % 4) if w == (0, 1) else 3
                for H, scale in ((1, m), (2, 2*m), (3, 6*m)):
                    digits = list(common_digits(*[(c*q-p, scale*q) for p, q in endpoints]))
                    cutoff = transform(w, v[1200])[1]
                    eta = list(columns(digits))
                    self.assertGreater(eta[-1][1], cutoff)
                    by_den = {z: orig[i+1] for i, z in enumerate(list(columns(orig))[:-1])
                              if z[1] <= cutoff}
                    bad = set()
                    for j, (r, n) in enumerate(eta[:-1]):
                        if not 2 <= n <= cutoff or digits[j+1] < 2*scale:
                            continue
                        g = gcd(n, scale)
                        p, q = (c*n-scale*r)//g, n//g
                        self.assertGreater(q, 1)
                        self.assertIn((p, q), by_den)
                        if (p-c*q) % m == 0:
                            checked[0] += 1
                        else:
                            checked[1] += 1
                            self.assertGreater(g, H)
                            self.assertGreaterEqual(by_den[p, q], 2*(H+1)**2-1)
                            self.assertLessEqual(q*(H+1), cutoff)
                            self.assertNotIn((p, q), bad)
                            bad.add((p, q))
        self.assertTrue(all(checked))


if __name__ == '__main__':
    main()
