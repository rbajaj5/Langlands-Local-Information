"""Rational checks for RECURRENCE.md. Run with Python 3.10+, without -O."""

from fractions import Fraction as F
from functools import cache
from itertools import groupby
from math import factorial, gcd, prod

from order_tail import K, R, SCALE, ceil_div, odd_order, odd_sieve
from oscillation import cost, convergents

N = 1020
CAP = 128


def small_periods():
    # Any primitive scalar Fibonacci state mod 4 has one zero in six.
    for a in range(4):
        for b in range(4):
            if gcd(a, b, 4) != 1:
                continue
            x, y = a, b
            hits = 0
            for _ in range(6):
                hits += (x != 0)
                x, y = y, (x + y) % 4
            assert hits == 5 and (x, y) == (a, b)
    # In twelve columns (ell,m) hits (odd,even) mod 2 and ell+m=0 mod 3.
    for a in range(6):
        for b in range(6):
            for c in range(6):
                for d in range(6):
                    if gcd(a*d-b*c, 6) != 1:
                        continue
                    x, y = (a, b), (c, d)
                    hits = low = 0
                    for _ in range(12):
                        ell, m = x
                        g = pow(3, ell, 7) * pow(2, -m, 7) % 7
                        hit = (ell % 2 == 1 and (ell + m) % 3 == 0)
                        assert hit == (g == 6)
                        hits += hit
                        low += (hit and m % 2 == 0)
                        x, y = y, tuple((u + v) % 6 for u, v in zip(x, y))
                    assert (hits, low) == (2, 1)
    assert all(pow(3, ell, 11) * pow(2, -m, 11) % 11 != 10
               for ell in range(10) for m in range(0, 10, 2))
    for p in (5, 17, 257):
        # The 2-parts of the orders exclude equality at odd ell and even m.
        assert pow(3, (p-1)//2, p) == p-1
    assert N % 60 == 0


@cache
def rank(h):
    x, y = 0, 1 % h
    for r in range(1, h*h + 1):
        x, y = y, (x + y) % h
        if x == 0:
            return r
    raise AssertionError("Fibonacci state failed to return")


def truncated_rank(h, fib_product):
    if fib_product % h:
        return CAP
    x, y = 0, 1 % h
    for r in range(1, CAP):
        x, y = y, (x + y) % h
        if x == 0:
            return r
    return CAP


def prime_bounds():
    x, y, fib_product = 0, 1, 1
    for _ in range(1, CAP):
        x, y = y, x + y
        fib_product *= x
    special = {5: F(5, 6), 7: F(1, 6), 11: F(2, 15)}
    sieve = odd_sieve(R)
    small = medium = 0
    for p in range(5, R, 2):
        if sieve[p // 2]:
            continue
        h = odd_order(p, sieve)
        if pow(2, h, p) == pow(3, h, p) == 1:
            continue
        if p <= K:
            r = rank(h)
            assert min(CAP, r) == truncated_rank(h, fib_product)
            f = special.get(p, F(1, r))
            small += ceil_div(cost(p) * f.numerator, f.denominator)
        else:
            r = truncated_rank(h, fib_product)
            medium += ceil_div(SCALE, (p - 1) * r)
    print(f"Frequency terms in units of 1/{SCALE}: small={small}, medium={medium}")
    assert F(small, SCALE) < F(35787, 100000)
    assert F(medium, SCALE) < F(336, 100000)


def taylor(x, degree):
    return sum(x**j / factorial(j) for j in range(degree + 1))


def margins():
    # exp(.482) > 1.619 > golden ratio.
    x = F(1619, 1000)
    assert taylor(F(482, 1000), 5) > x and x*x > x + 1
    low = prod(F(p - 1, p) for p in (5, 7, 17, 257))
    assert low < F(643, 1000)
    # See the explicit tail hypothesis in RECURRENCE.md.
    L = 10**7
    assert 3162**2 < L and taylor(F(17), 40) > L
    assert F(101, 100) * (F(4, 3162) + F(54 * 18, L)) < F(138, 100000)
    assert 2 * L * F(16, 77) < taylor(F(153, 10), 40)
    mean = (F(35787 + 336 + 90 + 138, 100000)
            + F(130, 1000)*F(482, 1000) + F(153, 10*N))
    assert mean == F(44117, 100000)
    assert taylor(-mean, 9) > F(643, 1000)
    print(f"Low beta <= {low}, mean cost < {mean}, high beta > 643/1000")
    assert taylor(F(-355, 1000), 7) > F(7, 10)


def observed():
    digits, _ = convergents(12512)
    runs = []
    start = 1
    for digit, block in groupby(digits[1:]):
        size = sum(1 for _ in block)
        if digit == 1:
            runs.append((size, start))
        start += size
    longest = max(x for x, _ in runs)
    print("Longest runs in digits 1..12512:", longest, "starting at",
          [i for x, i in runs if x == longest])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the checks.")
    small_periods()
    margins()
    observed()
    prime_bounds()
