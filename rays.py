"""Finite checks for four projective directions modulo odd primorials."""

from fractions import Fraction as F
from math import gcd, isqrt

from order_tail import odd_sieve
from oscillation import convergents

N, SCALE = 2**22, 10**14
RAYS = ((0, 1), (3, 1), (5, 3), (3, 5))


def radical_table():
    """Entry k is the odd radical of k and of 2*k."""
    odd_rad = [1] * (N // 2)
    for p in range(3, N // 2, 2):
        if odd_rad[p] == 1:
            for k in range(p, N // 2, p):
                odd_rad[k] *= p
    return odd_rad


def candidate_products(odd_rad):
    sieve = odd_sieve(N)
    values = {r: F(1) for r in RAYS}
    for u, v in RAYS:
        assert gcd(u, v) == 1 and max(3**u, 2**v) < 2**8
    for p in range(7, N, 2):
        if sieve[p // 2]:
            continue
        d = (p - 1) // odd_rad[p // 2]
        for u, v in RAYS:
            if pow(3, u*d, p) == pow(2, v*d, p):
                values[u, v] *= F(p-1, p)
    assert [int(x*10**9) for x in values.values()] == [
        920020927, 887685955, 884730475, 866986193]
    for r, value in values.items():
        print(r, 'product x10^9 floored', int(value*10**9))
        assert value > F(866, 1000)


def tail(odd_rad):
    # Geometric product for sum 1/(sqrt(d) rad_odd(d)), even d.
    # The log of the omitted Euler factors is at most 7/(6 sqrt(47)) < 7/40.
    small = F(2415, 1000)
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
        small *= 1 + F(1000, p*(isqrt(10**6*p)-1000))
    assert 40**2 < 6**2*47
    assert small / (1-F(7, 40)) < F(13, 2)

    partial = units = 0
    for k in range(1, N // 2):
        d, r = 2*k, odd_rad[k]
        E, a = d*r, 8*d // 22
        partial += isqrt(SCALE**2 // d) // r
        bits = (1 + a*E // N).bit_length()
        units += 2 + min(SCALE*a // N, SCALE // max(E, N) +
                         SCALE*694*bits // (1000*E))
    assert F(partial, SCALE) > F(53, 10)
    assert F(units, SCALE) < F(63, 1000)
    assert F(17, 2048) * (F(13, 2) - F(53, 10)) < F(11, 1000)
    lower = F(866, 1000) * (1 - F(74, 1000))
    assert lower == F(801916, 10**6)
    assert lower - F(866, 1000) * F(138, 100000) > F(4, 5)
    print('partial lower, charge upper, scale', partial, units, SCALE)


def returns():
    digits, _ = convergents(65536)
    moduli = [1]
    for q in (3, 5, 7, 11, 13, 17):
        moduli.append(moduli[-1]*q)
    modulus = 4*moduli[-1]
    prev, cur = (1, 0), (0, 1)
    hits = {L: [] for L in moduli}
    for i, a in enumerate(digits[1:], 1):
        prev, cur = cur, tuple((x + a*y) % modulus for x, y in zip(prev, cur))
        x, y = cur
        if (x+y) % 4:
            continue
        for L in moduli:
            rays = [r for r in RAYS if (r[1]*x-r[0]*y) % L == 0]
            if not rays:
                break
            hits[L].append((i, rays))
    assert [len(hits[L]) for L in moduli] == [10976, 5500, 1850, 251, 25, 3, 0]
    assert hits[15015] == [(10844, [(3, 1)]), (22653, [(5, 3)]), (33891, [(5, 3)])]
    for L in moduli:
        print(L, [sum(r in rays for _, rays in hits[L]) for r in RAYS],
              'union', len(hits[L]))
        if 0 < len(hits[L]) < 10:
            print(hits[L])


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Please enable assertions.')
    rad = radical_table()
    candidate_products(rad)
    tail(rad)
    returns()
