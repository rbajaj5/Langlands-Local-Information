"""Use exact rational enclosures on both sides of the denominator test."""
from unittest import TestCase, main

from mediant import lift, residue, transform, RAYS
from oscillation import convergents
from test_ultrafilter import columns, common_digits


def eta_columns(endpoints, M, c, h, j, k):
    D = M+h
    bounds = []
    for P, q in endpoints:
        Q = q+j*M*P
        bounds.append(((c+M*k)*Q-P, M*D*Q))
    return list(columns(common_digits(*bounds)))


class MediantTests(TestCase):
    def test_forward(self):
        orig = list(columns(convergents(768)[0]))
        for w in RAYS:
            rows = [transform(w, *pt) for pt in orig]
            for M in (12, 60, 420, 4620):
                c = residue(w, M)
                hits = 0
                for i in range(4, 600):
                    P, q = rows[i]
                    if (P-c*q) % M:
                        continue
                    P0, u = rows[i-1]
                    h = -1 if 2*u <= q else 1
                    D = M+h
                    j, k = lift(M, c, h, P, q, P0, u)
                    Q, U = q+j*M*P, u+j*M*P0
                    R, N = (c*Q-P)//M+k*Q, D*Q
                    aux = eta_columns(rows[-2:], M, c, h, j, k)
                    t = aux.index((R, N))
                    self.assertGreater(t, 0)
                    self.assertEqual(N+aux[t-1][1], M*(Q+U))
                    hits += 1
                if M <= 60:
                    self.assertTrue(hits)

    def test_converse_every_small_shift(self):
        orig = list(columns(convergents(150)[0]))
        M = 12
        for w in RAYS:
            rows = [transform(w, *pt) for pt in orig]
            c = residue(w, M)
            found = set()
            bound = rows[80][1]
            for h in (-1, 1):
                D = M+h
                for j in range(D):
                    for k in range(D):
                        aux = eta_columns(rows[-2:], M, c, h, j, k)
                        self.assertGreater(aux[-1][1], D*(1+3*j*M)*bound)
                        for (_, s), (R, N) in zip(aux, aux[1:]):
                            if N % D or (N+s) % M:
                                continue
                            Q, W = N//D, (N+s)//M
                            if not Q < W < 2*Q:
                                continue
                            P = (c+M*k)*Q-M*R
                            q = Q-j*M*P
                            self.assertGreater(q, 1)
                            if q < bound:
                                found.add((P, q))
            self.assertEqual(found, {(P, q) for P, q in rows[4:80] if (P-c*q) % M == 0})


if __name__ == "__main__":
    main()
