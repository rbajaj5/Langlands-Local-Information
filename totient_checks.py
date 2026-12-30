"""Finite checks for TOTIENT.md. Run with Python 3.10+ and assertions on.

The external zero-free estimates are mathematical inputs, not tested here.
All interval endpoints for the convergents and Euler products use integers
and rational arithmetic. The numerical margins are floating-point checks.
"""

from fractions import Fraction as F
from math import ceil, exp, floor, gcd, isqrt, log, prod


def primes_to(limit):
    sieve = bytearray([1]) * (limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit - p*p)//p + 1)
    return [p for p in range(2, limit + 1) if sieve[p]]


def divides(ell, m, b, p):
    """Valid for b a power of two and p >= 5 prime."""
    x, y = pow(3, ell, p), pow(2, m, p)
    return x != y and pow(x, b, p) == pow(y, b, p)


def check_modular():
    primes = primes_to(500)
    power_sets = {(p, r): {pow(t, r, p) for t in range(1, p)}
                  for p in primes for r in primes if r >= 5 and (p-1) % r == 0}
    cases = splits = 0
    for ell in range(1, 13):
        for m in range(1, 13):
            if gcd(ell, m) != 1:
                continue
            x, y = 3**ell, 2**m
            for b in (1, 2, 4, 8, 16, 32):
                value = sum(x**i * y**(b-1-i) for i in range(b))
                assert gcd(value, 6) == 1
                for p in primes[2:]:
                    assert (value % p == 0) == divides(ell, m, b, p)
                    cases += 1
            for (p, r), powers in power_sets.items():
                g = x * pow(y, -1, p) % p
                if pow(g, (p-1) & -(p-1), p) != 1:
                    continue
                u, v = ell % r, (-m) % r
                assert (u, v) != (0, 0)
                a = pow(3, u, p) * pow(2, v, p) % p
                assert a in powers and g in powers
                assert sum(pow(t, r, p) == a for t in range(1, p)) == r
                splits += 1
    assert cases and splits
    print(f"{cases} divisibility checks and {splits} full splitting checks passed.")


def check_sieve():
    """Check the truncated weights, quadratic form and a direct survivor count."""
    primes = primes_to(17)
    cut, limit = 50, 10_000
    factors = {1: ()}
    for p in primes:
        factors.update({d*p: ps + (p,) for d, ps in factors.items() if d*p <= cut})

    nu = {p: 1 if p <= 5 else 2 for p in primes}
    g = {d: prod((F(nu[p], p) for p in ps), start=F(1)) for d, ps in factors.items()}
    h = {d: prod((F(nu[p], p-nu[p]) for p in ps), start=F(1))
         for d, ps in factors.items()}
    total = sum(h.values())
    weights = {}
    for d, ps in factors.items():
        sub = sum(h[a] for a in factors if a*d <= cut and gcd(a, d) == 1)
        weights[d] = (-1)**len(ps) * prod(1 + h[p] for p in ps) * sub / total
        assert abs(weights[d]) <= 1
    assert weights[1] == 1
    for k, ps in factors.items():
        assert sum(weights[d]*g[d] for d in factors if d % k == 0) == (
            (-1)**len(ps) * h[k] / total)
    assert sum(weights[d]*weights[e]*g[d]*g[e]/g[gcd(d, e)]
               for d in factors for e in factors) == 1/total

    survivors = 0
    squares = F(0)
    for n in range(1, limit + 1):
        hit = {p for p in primes if n % p < nu[p]}
        survivors += not hit
        squares += sum(weights[d] for d, ps in factors.items()
                       if all(p in hit for p in ps))**2
    rounding = sum(d*g[d] for d in factors)**2
    assert survivors <= squares and abs(squares - limit/total) <= rounding
    print(f"Selberg identities and majorant passed ({survivors} survivors of {limit}).")


def check_margins():
    # At the endpoint L=400. Monotonicity for larger L is used in the proof.
    L = 400
    assert (4*L + L**2)*exp(-L/14) < 0.1
    assert (1.1/0.9)*20/19 < 2
    assert 2/7 / (9/20) < 2/3
    assert exp(0.578)*(1 + 1/log(20)**2) < 2
    assert exp(-0.577)*(1 + 1/(2*(L/7)**2)) < 0.6
    assert exp(-0.578)*(1 - 1/(2*L**2)) > 0.55
    assert 3*0.6**2*49 < 53
    assert exp(-L/10)*(1 + (1+9*L/20)**2)*L**2 < 1
    tail = 4/L**0.5 + 54*(1+log(L))/L
    lower = 3*0.55/L * exp(-1.2)
    assert tail < 1.15 and 1.01*tail < 1.2 and lower > 1/1000
    print(f"Route B arithmetic (rounded): tail bound {tail:.9f}, lower bound {lower:.9f}.")


def log_bounds(n, terms=48):
    """ln(n) = 2 atanh((n-1)/(n+1)), with a geometric upper bound on the tail."""
    t = F(n-1, n+1)
    part = 2*sum(t**(2*k+1)/(2*k+1) for k in range(terms))
    return part, part + 2*t**(2*terms+1)/((2*terms+1)*(1-t*t))


def convergents(count):
    a, b = log_bounds(2)
    c, d = log_bounds(3)
    lo, hi = a/d, b/c
    left, right = lo, hi
    h0, h1, k0, k1 = 0, 1, 1, 0
    for _ in range(count):
        digit = floor(left)
        assert digit == floor(right) and digit < left
        h0, h1 = h1, digit*h1+h0
        k0, k1 = k1, digit*k1+k0
        assert abs(h1*k0 - k1*h0) == 1
        frac = F(h1, k1)
        assert frac < lo or frac > hi
        yield h1, k1, "below" if frac < lo else "above"
        left, right = 1/(right-digit), 1/(left-digit)


def decimal_endpoint(value, rounder):
    units = rounder(value * 10**7)
    return f"{units // 10**7}.{units % 10**7:07d}"


def examples():
    cutoff = 3_000_000
    primes = primes_to(cutoff)[2:]
    print(f"Certified beta intervals, prime cutoff {cutoff}, rounded outwards.")
    print("Side      ell       m    b    lower        upper")
    data = list(convergents(12))[5:]
    for (ell, m, side), b in zip(data, (8, 16, 16, 32, 32, 64, 64), strict=True):
        upper = prod((F(p-1, p) for p in primes if divides(ell, m, b, p)), start=F(1))
        count = b*max(2*ell, m) // (cutoff.bit_length()-1)
        lower = upper * (1-F(count, cutoff))
        assert F(1, 1000) < lower <= upper <= 1
        print(f"{side:5} {ell:7} {m:7} {b:4}    {decimal_endpoint(lower, floor)}    "
              f"{decimal_endpoint(upper, ceil)}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    check_modular()
    check_sieve()
    check_margins()
    examples()
