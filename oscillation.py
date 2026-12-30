"""Certified convergent blocks and a Sobolev lower bound. Python 3.10+."""

from fractions import Fraction as F
from math import factorial

from order_tail import K, SCALE, ceil_div, odd_order, odd_sieve

SKIP = 512
WIDTH = 3000
BLOCKS = 4
LOW = F(57, 100)
LEVEL = F(544, 1000)
HIGH = F(58, 100)


def scaled_log(d, bits):
    """Enclose 2**bits * ln((d+1)/(d-1)) using the atanh series."""
    term = (1 << bits) // d
    total = j = 0
    while term:
        total += term // (2 * j + 1)
        term //= d * d
        j += 1
    return 2 * total, 2 * (total + j + 2)


def convergents(n):
    """Index 0 is 0/1. Return the digits and denominator bit lengths."""
    bits = 4 * (n + 100)
    x, X = scaled_log(3, bits)
    y, Y = scaled_log(2, bits)
    assert 0 < x < X < y < Y
    # Both endpoints have integer part 0. Invert and run Euclid in parallel.
    a, b, c, d = Y, x, y, X
    prev, cur = 0, 1
    digits, sizes = [0], [1]
    for _ in range(n):
        digit, rem = divmod(a, b)
        other, rem2 = divmod(c, d)
        assert digit == other and digit > 0 and rem and rem2, "raise precision"
        a, b, c, d = b, rem, d, rem2
        prev, cur = cur, digit * cur + prev
        digits.append(digit)
        sizes.append(cur.bit_length())
    return digits, sizes


def roots(p):
    """Nonidentity elements of power-of-two order in F_p^*."""
    order = (p - 1) & -(p - 1)
    a = 2
    while pow(a, (p - 1) // 2, p) == 1:
        a += 1
    generator = pow(a, (p - 1) // order, p)
    values = set()
    g = generator
    while g != 1:
        values.add(g)
        g = g * generator % p
    assert len(values) == order - 1
    return values


def cost(p):
    """Round -ln(1-1/p) up to units of 1/SCALE."""
    upper = sum(F(1, j * p**j) for j in range(1, 7)) + F(1, 7 * p**6 * (p - 1))
    return ceil_div(upper.numerator * SCALE, upper.denominator)


def psi(n, sieve):
    """Dedekind psi, with psi(1) = 1."""
    result = n
    while n > 1:
        p = 2 if n % 2 == 0 else (sieve[n // 2] or n)
        result += result // p
        while n % p == 0:
            n //= p
    return result


def primitive_mean(sieve):
    units = 0
    for p in range(5, K, 2):
        if sieve[p // 2]:
            continue
        h = d = odd_order(p, sieve)
        while pow(2, d, p) != 1 or pow(3, d, p) != 1:
            d *= 2
        probability = F(1, psi(h, sieve)) - F(1, psi(d, sieve))
        units += ceil_div(cost(p) * probability.numerator, probability.denominator)
    assert F(units, SCALE) < F(33, 100)
    print(f"primitive mean through {K} <= {units}/{SCALE}")


def low_witness(digits):
    # A single primitive column modulo 11520 forces these six primes.
    old, cur = (1, 0), (0, 1)
    for digit in digits[1:6630]:
        old, cur = cur, tuple((a + digit * b) % 11520 for a, b in zip(old, cur))
    assert cur == (10717, 5321)
    product = F(1)
    for p in (5, 7, 11, 17, 37, 257):
        assert 11520 % (p - 1) == 0
        g = pow(3, 10717, p) * pow(2, -5321, p) % p
        assert g != 1 and pow(g, 256, p) == 1
        product *= F(p - 1, p)
    assert product < LOW
    print("low witness (10717,5321) mod 11520 gives beta <=", product)


def small_primes(digits):
    n = len(digits)
    totals = [0] * n
    products = [F(1)] * n
    sieve = odd_sieve(K)
    primitive_mean(sieve)
    for p in range(5, K, 2):
        if sieve[p // 2]:
            continue
        good = roots(p)
        weight = cost(p)
        factor = F(p - 1, p)
        u, v = 3, pow(2, -1, p)
        for i in range(1, n):
            u, v = v, u * pow(v, digits[i], p) % p
            if v in good:
                totals[i] += weight
                if pow(v, 256, p) == 1:
                    products[i] *= factor
    return totals, products


def check_block(first, sizes, totals, products):
    last = first + WIDTH - 1
    mean = F(sum(totals[first:last+1]), WIDTH * SCALE)
    growth = F(694, 1000) * (sizes[last] - sizes[first] + 1) / WIDTH
    initial = F(694, 1000) * (4 * sizes[last]).bit_length() / WIDTH
    assert sizes[first] > 64
    upper = mean + F(17, 100) * growth + F(1, 1000) + initial + F(3, 2**64)
    low = [i for i in range(first, last + 1) if products[i] <= LOW]
    assert upper < LEVEL and low
    bounds = [ceil_div(v.numerator * 10**6, v.denominator) for v in (mean, growth, upper)]
    print(first, last, *bounds, len(low), low[0])
    many = WIDTH * (1 - upper / LEVEL)
    high_count = ceil_div(many.numerator, many.denominator)
    energy = F(2 * len(low) * high_count, WIDTH**2) * (1 - LOW / HIGH)
    print("high count >=", high_count, "energy >=", energy)


def main():
    assert sum((-LEVEL)**k / factorial(k) for k in range(10)) > HIGH
    assert sum(F(-346, 1000)**k / factorial(k) for k in range(6)) > F(7, 10)
    digits, sizes = convergents(SKIP + WIDTH * BLOCKS)
    assert digits[:8] == [0, 1, 1, 1, 2, 2, 3, 1]
    low_witness(digits)
    totals, products = small_primes(digits)
    print("Upper bounds on mean, growth and log cost in millionths")
    print("first last mean+ growth+ log_cost+ low_count first_low")
    for block in range(BLOCKS):
        check_block(SKIP + 1 + WIDTH * block, sizes, totals, products)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the checks.")
    main()
