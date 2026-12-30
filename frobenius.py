"""Check Frobenius classes via finite-field polynomial gcds. Standard library."""

from collections import Counter
from math import isqrt


def trim(poly):
    while poly and not poly[-1]:
        poly.pop()
    return poly


def gcd_degree(a, b, p):
    """Polynomial gcd degree over F_p, coefficients in increasing order."""
    a, b = trim(a[:]), trim(b[:])
    while b:
        inverse = pow(b[-1], -1, p)
        while len(a) >= len(b):
            shift = len(a) - len(b)
            m = a[-1] * inverse % p
            for j, c in enumerate(b):
                a[shift+j] = (a[shift+j] - m*c) % p
            trim(a)
        a, b = b, a
    return len(a) - 1


def degrees(d, ell):
    assert ell > 2 and d % ell and all(ell % i for i in range(2, isqrt(ell)+1))
    f = [-2 % ell] + [0]*(d-1) + [1]
    roots = {}
    factors = []
    for k in range(1, d+1):
        # Reduce X^(ell^k)-X modulo X^d-2 before taking the gcd.
        q, r = divmod(ell**k, d)
        poly = [0]*d
        poly[r] = pow(2, q, ell)
        poly[1] = (poly[1]-1) % ell
        total = gcd_degree(f, poly, ell)
        roots[k] = total - sum(v for j, v in roots.items() if k % j == 0)
        assert roots[k] >= 0 and roots[k] % k == 0
        factors.extend([k]*(roots[k]//k))
    assert sum(factors) == d
    return factors


def moves(d):
    h = pow(2, -1, d)
    return tuple(tuple((a*i+b)*h % d for i in range(d))
                 for a, b in [(1, 0), (3, 1), (3, 0)])


def cycles(perm):
    todo = set(range(len(perm)))
    assert set(perm) == todo
    lengths = []
    while todo:
        j = min(todo)
        k = 0
        while j in todo:
            todo.remove(j)
            j = perm[j]
            k += 1
        lengths.append(k)
    return sorted(lengths)


def check():
    for d, a_prime, b_prime in [(5, 3, 19), (25, 13, 89)]:
        a, b, _ = moves(d)
        for name, perm, ell in [('A', a, a_prime), ('B', b, b_prime)]:
            assert (perm[1]-perm[0]) % d == ell % d
            lens = cycles(perm)
            assert lens == degrees(d, ell)
            print(f'd={d}, {name}, prime {ell}, cycles = factor degrees = {lens}')
    a, b, b0 = moves(5)
    assert cycles(b) == cycles(b0)
    traces = []
    for move in (b, b0):
        shifts = Counter((a[a[move[i]]] - i) % 5 for i in range(5))
        traces.append(shifts[0])
        assert shifts == ({2: 5} if move == b else {0: 5})
    assert traces == [0, 5]
    print('Mixed traces for A^2 B and A^2 B0:', traces)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so assertions are enabled.')
    check()
