"""Verify the Poissonized DTC identity. Python 3.10+, standard library only.

For f a Boolean table, bit j of its index is switch j, numbered from zero.
All identities involving slopes and the rational noise test are exact.
The Poisson and normal comparisons at the end are numerical illustrations.
"""

from fractions import Fraction as F
from math import comb, erf, exp, expm1, fsum, isclose, log2, sqrt

from switch_cases import CASES, accepted


def pairs(n, j):
    """Pairs of words differing only in bit j."""
    step = 1 << j
    for start in range(0, n, 2 * step):
        for i in range(start, start + step):
            yield i, i + step


def by_degree(flags, s):
    """Integer Walsh coefficients, with nonconstant energy grouped by degree."""
    w = list(flags)
    for j in range(s):
        for i, k in pairs(len(w), j):
            w[i], w[k] = w[i] + w[k], w[i] - w[k]
    levels = [0] * (s + 1)
    for mask in range(1, len(w)):
        levels[mask.bit_count()] += w[mask] ** 2
    assert sum(levels) == w[0] * (len(w) - w[0])
    return levels


def at_half_retention(flags, s):
    """At t = s ln 2, each bit changes with probability 1/4.

    Apply the actual transition matrix in each coordinate. Defer division
    by 4**s until the end. This calculation uses no Fourier coefficients.
    """
    v = list(flags)
    for j in range(s):
        for i, k in pairs(len(v), j):
            v[i], v[k] = 3 * v[i] + v[k], v[i] + 3 * v[k]
    stay = F(sum(y for x, y in zip(flags, v) if x), sum(flags) * 4**s)
    mu = F(sum(flags), len(flags))
    return (stay - mu) / (1 - mu)


def check(flags):
    n, a = len(flags), sum(flags)
    s = n.bit_length() - 1
    assert n == 1 << s and set(flags) == {0, 1}
    mu = F(a, n)

    # On a two-point fiber with both completions accepted the conditional
    # entropy is one bit. Count each of its two accepted words.
    conditional_bits = F(2 * sum(flags[i] * flags[k] for j in range(s)
                                 for i, k in pairs(n, j)), a)
    corrected_dtc = s - conditional_bits  # DTC minus log2(mu)
    rate = corrected_dtc / (2 * s * (1 - mu))

    # Start at each accepted word and count exits under one random redraw.
    exits = sum(1 - flags[x ^ (1 << j)] for x in range(n) if flags[x]
                for j in range(s))
    assert rate == F(exits, 2 * a * s) / (1 - mu)

    weights = [F(w, a * (n - a)) for w in by_degree(flags, s)]
    assert rate == sum(k * w for k, w in enumerate(weights)) / s
    assert F(1, s) <= rate <= 1
    half = sum(w / 2**k for k, w in enumerate(weights))
    assert half == at_half_retention(flags, s)
    return rate, half, weights


def tiny():
    count = 0
    for s in range(1, 4):
        n = 1 << s
        for table in range(1, (1 << n) - 1):
            check(bytes((table >> x) & 1 for x in range(n)))
            count += 1
    print(f"All {count} nonconstant Boolean tables on 1 to 3 bits passed.")
    for s in (1, 2, 5):
        assert check(bytes(x & 1 for x in range(1 << s)))[0] == F(1, s)
        parity = bytes(x.bit_count() % 2 == 0 for x in range(1 << s))
        assert check(parity)[0] == 1
    for support, expected in [((0, 1, 2, 4), F(13, 32)), ((0, 1, 2, 5), F(3, 8))]:
        rate, half, _ = check(bytes(x in support for x in range(8)))
        assert rate == F(1, 2) and half == expected
        print(f"  {support}  rate={rate}  C(3 ln 2)={half}")


def arithmetic():
    expected = {(27, 17, 16): F(2880, 5359), (46, 29, 4): F(690896896, 1159346235)}
    for params in CASES:
        flags = accepted(*params)
        s = len(flags).bit_length() - 1
        rate, half, weights = check(flags)
        assert rate == expected[params]
        c1 = fsum(float(w) * exp(-k / s) for k, w in enumerate(weights))
        mu = F(sum(flags), len(flags))
        dtc = float(2 * s * (1 - mu) * rate) + log2(mu)
        print(f"case={params}  s={s}  accepted={sum(flags)}/{len(flags)}")
        print(f"  rate={rate} ({float(rate):.9f})  DTC={dtc:.9f} bits")
        print(f"  C(1)={c1:.9f}  C(s ln 2)={half}")


def poisson_tv(s, p, mean):
    """Total variation via the overlap of two probability mass functions."""
    mass = exp(-mean)
    overlap = []
    for k in range(s + 1):
        binom = comb(s, k) * p**k * (1 - p)**(s - k)
        overlap.append(min(binom, mass))
        mass *= mean / (k + 1)
    return 1 - fsum(overlap)


def normal_gap(s):
    """Check both sides of every jump of the standardized Bin(s, 1/4) CDF."""
    mean, sigma = s / 4, sqrt(3 * s / 16)
    cumulative = 0
    gap = 0.0
    for k in range(s + 1):
        phi = (1 + erf((k - mean) / (sigma * sqrt(2)))) / 2
        left = cumulative / 4**s
        cumulative += comb(s, k) * 3**(s - k)
        gap = max(gap, abs(left - phi), abs(cumulative / 4**s - phi))
    assert cumulative == 4**s
    return gap


def counts():
    print("Numerical count comparisons. Both Poisson targets have mean 1/2.")
    print("s    TV(t=1)    TV(eps=1/s)  normal gap(t=s ln 2)  BE factor")
    for s in (8, 15, 64, 256):
        clock = poisson_tv(s, -expm1(-1 / s) / 2, 0.5)
        redraw = poisson_tv(s, 1 / (2 * s), 0.5)
        assert clock <= 1 / (8 * s) + 1e-12
        assert redraw <= 1 / (4 * s) + 1e-12
        p = F(1, 4)
        third = p * (1 - p)**3 + (1 - p) * p**3
        factor = float(s * third) / sqrt(float(s * p * (1 - p)))**3
        assert isclose(factor, 5 / (2 * sqrt(3 * s)))
        print(f"{s:<4} {clock:.8f}  {redraw:.8f}    {normal_gap(s):.8f}             {factor:.8f}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    tiny()
    arithmetic()
    counts()
