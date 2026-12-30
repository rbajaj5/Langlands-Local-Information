"""Critical noise profile. Standard library, Python 3.10+.

Exact finite Boolean calculations are separate from the arithmetic proxy.
The latter is asymptotic and comes with no finite sieve error estimate.
"""

from fractions import Fraction as F
from functools import cache
from math import ceil, exp, fsum, gcd, isclose, isqrt, pi, prod, sin

from poisson_dtc import by_degree, pairs
from switch_cases import CASES, accepted

POINTS = (1, 2, 4)


def finite_curve(flags, c, levels):
    """Exact C_s(c/s) by separate Walsh and transition calculations."""
    n, a = len(flags), sum(flags)
    s = n.bit_length() - 1
    assert 0 <= c <= s
    via_walsh = sum(v * F(s - c, s)**k for k, v in enumerate(levels)) / (a * (n - a))
    # Each coordinate changes with probability c/(2s).
    v = list(flags)
    stay = 2 * s - c
    for j in range(s):
        for i, k in pairs(n, j):
            v[i], v[k] = stay*v[i] + c*v[k], c*v[i] + stay*v[k]
    joint = F(sum(y for x, y in zip(flags, v) if x), n * (2*s)**s)
    mu = F(a, n)
    assert via_walsh == (joint - mu**2) / (mu * (1 - mu))
    return via_walsh


def subgroup(q):
    """Generate <2,3,-1> modulo q. Including -1 preserves sin squared."""
    group, work = {1}, [1]
    while work:
        x = work.pop()
        for y in (2*x % q, 3*x % q, -x % q):
            if y not in group:
                group.add(y)
                work.append(y)
    return sorted(group)


@cache
def rates(q):
    """One equally weighted rate per multiplicative coset."""
    assert q > 1 and gcd(q, 6) == 1
    h, seen, values = subgroup(q), set(), []
    for a in range(1, q):
        if a in seen or gcd(a, q) != 1:
            continue
        coset = [a*x % q for x in h]
        seen.update(coset)
        values.append(fsum(sin(pi*x/q)**2 for x in coset) / len(h))
    assert len(values) * len(h) == len(seen)
    return tuple(values)


def terms(primes, cap):
    """Yield squarefree q>1 up to cap with phi(q) and Moebius(q)."""
    def visit(start, q, phi, sign):
        for i in range(start, len(primes)):
            p = primes[i]
            if p*q > cap:
                break
            child = q*p, phi*(p-1), -sign
            yield child
            yield from visit(i+1, *child)

    yield from visit(0, 1, 1, 1)


def mixture(primes, beta, cap):
    """Return finite rates with their weights, and the remaining mass.

    primes is an increasing list of distinct primes >= 5. beta can be a
    lower bound. Then the listed weights are also lower bounds.
    """
    pieces = []
    remaining = F(1)
    for q, phi, sign in terms(primes, cap):
        values = rates(q)
        assert isclose(fsum(1 - 2*x for x in values) / len(values),
                       sign / phi, abs_tol=2e-14)
        mass = beta / ((1 - beta) * phi)
        remaining -= mass
        pieces.extend((x, mass / len(values)) for x in values)
    assert 0 <= remaining < 1
    return pieces, remaining


def evaluate(pieces, c):
    return fsum(float(mass) * exp(-c*x) for x, mass in pieces)


def direct_walk(modulus, c):
    """Independent check on a fixed modulus, with at most 40 jumps summed."""
    steps = subgroup(modulus)
    good = [gcd(i, modulus) == 1 for i in range(modulus)]
    density = sum(good) / modulus
    state = [x / sum(good) for x in good]  # start uniform on accepted residues
    weight = exp(-c/2)
    answer = 0.0
    for k in range(41):
        prob = fsum(x for x, ok in zip(state, good) if ok)
        answer += weight * (prob - density) / (1 - density)
        weight *= c / (2 * (k+1))
        state = [fsum(state[(i-x) % modulus] for x in steps) / len(steps)
                 for i in range(modulus)]
    return answer


def verify_cover():
    """Check the eight primes by modular arithmetic, including primality."""
    # Orders used in Section 2 of CONVERGENCE.md are powers of two.
    for p, order in ((5, 4), (17, 8), (257, 16)):
        assert pow(3, (p-1)//2, p) == p-1
        assert pow(2, order//2, p) == p-1
    print("Orders of 3 and 2 checked at 5, 17 and 257.")
    for line, k in enumerate((14, 20, 6, 52, 26, 4, 390, 50)):
        p = 7 * 2**k + 1
        assert (2**k + 1)**2 > p
        assert pow(3, (p-1)//2, p) == p-1
        assert pow(2, (p-1)//2, p) == 1
        a, b = pow(3, 2**k, p), pow(2, 2**k, p)
        if line < 7:
            assert a != 1 and pow(a, line, p) == b
        else:
            assert a == 1 and b != 1
    print("All eight prime and projective-line certificates passed.")


def prime_list(limit):
    sieve = bytearray([1]) * (limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit - p*p)//p + 1)
    return [p for p in range(5, limit+1) if sieve[p]]


def truncated(m, ell, b, primes, cutoff, cap):
    """Enclose the arithmetic proxy without constructing or factoring T."""
    assert b > 1 and b & (b-1) == 0 and 5 <= cap <= cutoff
    known = []
    for p in primes:
        x, y = pow(3, ell, p), pow(2, m, p)
        if x != y and pow(x, b, p) == pow(y, b, p):
            known.append(p)
    # T < 2**(b*max(2*ell,m)). Every unseen prime exceeds cutoff.
    count = (b * max(2*ell, m)) // (cutoff.bit_length() - 1)
    beta_known = prod(F(p-1, p) for p in known)
    lower = beta_known * (1 - F(count, cutoff))
    if not known or lower <= 0:
        raise ValueError("Increase the prime cutoff for a useful enclosure.")
    return mixture(known, lower, cap)


def row(label, values):
    print(f"{label:<23}", " ".join(f"{float(x):.9f}" for x in values))


def main():
    verify_cover()
    print("Columns in each group: c=1, c=2, c=4.")
    print("Finite C_s(c/s). Exact fractions checked two ways, displayed rounded.")
    for params in CASES:
        flags = accepted(*params)
        levels = by_degree(flags, len(flags).bit_length()-1)
        row(str(params), [finite_curve(flags, c, levels) for c in POINTS])
    print("Fixed prime controls. Independent Poisson walk agrees within 2e-12.")
    for primes in ([5], [17], [5, 7], [73], [5, 17]):
        q = prod(primes)
        beta = prod(F(p-1, p) for p in primes)
        pieces, left = mixture(primes, beta, q)
        assert left == 0
        slope = (1 - prod(F(p-2, p-1) for p in primes)) / (2 * (1-beta))
        assert abs(fsum(x*float(mass) for x, mass in pieces) - slope) < 2e-14
        values = [evaluate(pieces, c) for c in POINTS]
        for c, value in zip(POINTS, values):
            assert abs(value - direct_walk(q, c)) < 2e-12
        if q == 85:
            assert len(pieces) == 3
            for c, value in zip(POINTS, values):
                explicit = (16*exp(-5*c/8) + 4*exp(-17*c/32) + exp(-63*c/128)) / 21
                assert abs(value - explicit) < 2e-14
        row(f"mod {q}", values)
    row("escape exp(-c/2)", [exp(-c/2) for c in POINTS])
    cutoff, cap = 3_000_000, 20_000
    primes = prime_list(cutoff)
    print(f"Arithmetic proxy only. Prime cutoff {cutoff}, divisor cap {cap}.")
    print("Each row omits at most the stated mass. No finite sieve error included.")
    for m, ell, b in [(65, 41, 16), (84, 53, 16), (485, 306, 32), (1054, 665, 32)]:
        pieces, left = truncated(m, ell, b, primes, cutoff, cap)
        row(str((m, ell, b)), [evaluate(pieces, c) for c in POINTS])
        units = ceil(left * 10**9)
        print(f"  omitted mass <= {units / 10**9:.9f}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    main()
