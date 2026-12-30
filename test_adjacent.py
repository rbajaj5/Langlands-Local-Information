"""Integer and rational enclosure checks for ADJACENT.md."""
from math import gcd
from unittest import TestCase, main

from mediant import RAYS, residue, transform
from oscillation import convergents
from test_ultrafilter import columns, common_digits


def auxiliary(endpoints, M, c, j, k):
    """Certify the initial digits of eta directly from adjacent enclosures."""
    bounds = []
    for p, q in endpoints:
        Q = q + j*M*p
        bounds.append(((c + M*k)*Q - p, M*(M+1)*Q))
    return list(columns(common_digits(*bounds)))


def case(M, s, N):
    if not 0 < s < N or N % M:
        return None
    if s % (M+1) == 0:
        return 'A'
    if (s+N) % (M+1) == 0 and M*s < N:
        return 'B'
    return None


def recover(M, c, j, k, previous, current):
    r0, s = previous
    r1, N = current
    branch = case(M, s, N)
    if branch is None:
        return None
    b = int(branch == 'B')
    L, R = s+b*N, r0+b*r1
    Q = L // (M+1)
    P = (c+M*k)*Q - M*R
    return P, Q-j*M*P


class AdjacentTests(TestCase):
    def test_both_branches(self):
        orig = list(columns(convergents(8192)[0]))
        examples = (
            (12, (5, 3),   20, 0,  8,   28, 'A',   14),
            (12, (5, 3),  200, 0,  3,  174, 'B',   28),
            (60, (5, 3),  260, 1,  4,  246, 'A',    3),
            (60, (3, 1), 8017, 0, 14, 8095, 'B', 5921),
        )
        for M, w, i, j, k, h, branch, ratio in examples:
            with self.subTest(modulus=M, index=i):
                D, c = M+1, residue(w, M)
                p, q = transform(w, *orig[i])
                p1, q1 = transform(w, *orig[i+1])
                self.assertEqual((p-c*q) % M, 0)
                first = next(t for t in range(D) if gcd(q1+t*M*p1, D) == 1)
                self.assertEqual(first, j)
                Q, Q1 = q+j*M*p, q1+j*M*p1
                self.assertEqual((p1*pow(Q1, -1, D)-c)*pow(M, -1, D) % D, k)
                endpoints = [transform(w, *pt) for pt in orig[-2:]]
                # Verify that the shear preserves this pair of successors.
                z = [(x, y+j*M*x) for x, y in endpoints]
                zcols = list(columns(common_digits(*z)))
                u = zcols.index((p, Q))
                self.assertEqual(zcols[u+1], (p1, Q1))
                aux = auxiliary(endpoints, M, c, j, k)
                C = c+M*k
                R, L = (C*Q-p)//M, D*Q
                R1, N = (C*Q1-p1)//D, M*Q1
                b = int(L > N)
                self.assertEqual(aux[h], (R1, N))
                self.assertEqual(aux[h-1], (R-b*R1, L-b*N))
                s = aux[h-1][1]
                self.assertEqual((case(M, s, N), N//s), (branch, ratio))
                self.assertEqual(recover(M, c, j, k, aux[h-1], aux[h]), (p, q))

    def test_strict_boundary(self):
        orig = list(columns(convergents(30)[0]))
        endpoints = [transform((3, 5), *pt) for pt in orig[-2:]]
        aux = auxiliary(endpoints, 12, 3, 0, 1)
        self.assertEqual(aux[:2], [(0, 1), (1, 12)])
        self.assertIsNone(case(12, 1, 12))

    def test_all_small_shifts(self):
        orig = list(columns(convergents(150)[0]))
        for w in RAYS:
            rows = [transform(w, *pt) for pt in orig]
            bound = rows[80][1]
            for M in (12, 60):
                D, c = M+1, residue(w, M)
                expected = {(p, q) for p, q in rows[4:80] if (p-c*q) % M == 0}
                found, forced, short = set(), set(), set()
                for j in range(D):
                    for k in range(D):
                        aux = auxiliary(rows[-2:], M, c, j, k)
                        # A forward lift of any return before column 80
                        # uses its successor, whose denominator is at most bound.
                        self.assertGreater(aux[-1][1], M*(1+3*j*M)*bound)
                        for t, (prev, cur) in enumerate(zip(aux, aux[1:])):
                            hit = recover(M, c, j, k, prev, cur)
                            if hit is not None:
                                p, q = hit
                                self.assertGreater(q, 1)
                                if q < bound:
                                    found.add(hit)
                                    if j <= 1:  # D is prime for both M here.
                                        short.add(hit)
                            # Also test the one-way Legendre implication.
                            R, L = prev
                            if not t or L % D or gcd(L, M) != 1 or cur[1] < 2*L:
                                continue
                            Q = L//D
                            P = (c+M*k)*Q - M*R
                            q = Q-j*M*P
                            self.assertGreater(q, 1)
                            if q < bound:
                                forced.add((P, q))
                self.assertEqual(found, expected)
                self.assertEqual(short, expected)
                self.assertTrue(forced <= expected)


if __name__ == '__main__':
    main()
