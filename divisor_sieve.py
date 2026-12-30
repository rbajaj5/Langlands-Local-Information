"""Reindex large digits on related slopes. See CANCELLATION.md for the proof."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from math import floor, gcd, isqrt
import sys

from digit_witness import witness
from ultrafilter_check import MODULI, PRIMES, RAYS, read_digits

WINDOW = 64
LENGTH = 1 << 26
DIGITS_SHA = "24b8a2651114126a386d5ed26f94238fa2aabeb3ef6f01dc75419108959053b6"
SCREEN_SHA = "c2a51a0c7a1cb138b1b7bbb36cad16cbdb705cd004fb105722cc381d2c5cab98"


def mobius(primes):
    pairs = [(1, 1)]
    for p in primes:
        pairs += [(p*d, -mu) for d, mu in pairs]
    return sorted(pairs)


def image(row, x, y):
    if row == 2:
        return y, 2*y-x
    if row == 3:
        return x, 2*x-y
    return x, y


def shift(row, M):
    Q = M//4
    return Q*((3*Q) % 4) if row == 0 else 3


def tails(a, i, row):
    """Enclose the forward complete quotient B and predecessor ratio rho."""
    if not 4 <= i <= len(a)-WINDOW:
        raise ValueError("Insufficient digits")
    lo, hi = F(0), F(1)
    for d in reversed(a[i:i+WINDOW]):
        lo, hi = 1/(d+hi), 1/(d+lo)
    B = (1/hi, 1/lo)
    start = max(3, i-WINDOW)
    lo, hi = F(0), F(1)
    if start == 3:
        lo = hi = (F(2, 3), F(2, 3), F(3, 4), F(0))[row]
    for d in a[start:i]:
        lo, hi = 1/(d+hi), 1/(d+lo)
    return B, (lo, hi)


def stable(x, y):
    if x != y:
        raise ArithmeticError("Unresolved comparison, increase WINDOW")
    return x


def event(M, d, delta, previous, B, rho):
    """Return (denominator multiplier d*g, next digit, height pass) or None.

    delta and previous may be residues modulo M.
    """
    K = M//d
    k = gcd(K, delta)
    g = K//k
    weight = d*g
    cutoff = (2*M+1)*d
    low, high = B[0]+rho[0], B[1]+rho[1]
    if high <= 2*weight**2:
        return None
    strong = stable(M*low > (2*M+1)*weight**2,
                    M*high > (2*M+1)*weight**2)
    R = delta//k
    j0 = -previous*pow(R, -1, g) % g if g > 1 else 0
    j = j0-g*stable(*(floor((k*r+j0)/g) for r in rho))
    digit = stable(*(floor((k*x-j)/g) for x in B))
    assert (digit >= cutoff) <= strong <= (digit >= cutoff-1)
    if digit >= cutoff-1:
        return weight, digit, strong
    return None


def smooth(n, M):
    while n > 1:
        common = gcd(n, M)
        if common == 1:
            return False
        n //= common
    return True


def inverse_term(M, d, weight, digit, B, rho, limit=None):
    """Lower, exact, upper counts over smooth multipliers for one event."""
    upper = isqrt((digit+1)//((2*M+1)*d))
    if limit is not None:
        upper = min(upper, limit)
    lower_count = exact_count = upper_count = 0
    for b in range(1, upper+1):
        if smooth(b, M):
            threshold = (2*M+1)*(weight*b)**2
            exact = stable(*(M*(x+r) > threshold for x, r in zip(B, rho)))
            lower = digit >= (2*M+1)*d*b*b
            assert lower <= exact
            lower_count += int(lower)
            exact_count += int(exact)
            upper_count += 1
    return lower_count, exact_count, upper_count


def scan(a, rows, level, row):
    M = 4*MODULI[level]
    c = shift(row, M)
    divs = mobius((2,)+PRIMES[:level])
    totals = Counter()
    hits, strong_hits = [], []
    inverse = [0, 0, 0]
    rhs = 0
    for i, x0, y0, x, y in rows:
        P, q = image(row, x, y)
        U, u = image(row, x0, y0)
        delta, previous = c*q-P, c*u-U
        if delta % M == 0:
            hits.append(i)
        if a[i]+2 <= 2*(M//gcd(M, delta))**2:
            continue
        B, rho = tails(a, i, row)
        for d, mu in divs:
            if 2*d*d >= a[i]+2:
                break
            found = event(M, d, delta, previous, B, rho)
            if found is None:
                continue
            weight, digit, strong = found
            inv = inverse_term(M, d, weight, digit, B, rho)
            for j in range(3):
                inverse[j] += mu*inv[1+mu*(j-1)]
            assert weight <= M
            totals[mu, "upper"] += 1
            totals[mu, "exact"] += int(strong)
            totals[mu, "lower"] += int(digit >= (2*M+1)*d)
            if delta % M == 0 and strong:
                assert weight == d
                rhs += mu
                if d == 1:
                    strong_hits.append(i)
                    assert digit == witness(a, i, RAYS[row], M)[1]
    plus, minus = [[totals[mu, s] for s in ("lower", "exact", "upper")]
                   for mu in (1, -1)]
    lower, C, upper = plus[0]-minus[2], plus[1]-minus[1], plus[2]-minus[0]
    assert lower <= C == rhs <= upper
    assert inverse[0] <= inverse[1] == len(strong_hits) <= inverse[2]
    if level >= 7:
        assert hits == strong_hits
    print(PRIMES[level-1], row, *plus, *minus, lower, C, upper, *inverse, len(hits))
    return hits


def check_file(path, expected):
    h = sha256()
    with open(path, "rb") as stream:
        while block := stream.read(1 << 20):
            h.update(block)
    if h.hexdigest() != expected:
        raise ValueError(f"Unexpected SHA-256 for {path}")


def main(digits, screen):
    check_file(digits, DIGITS_SHA)
    check_file(screen, SCREEN_SHA)
    with open(screen, encoding="ascii") as f:
        lines = f.read().splitlines()
    assert lines.pop() == f"end {LENGTH}"
    rows = [tuple(map(int, line.split())) for line in lines]
    assert all(4 <= r[0] <= LENGTH-2*WINDOW for r in rows)
    f0, f1 = 0, 1
    for _ in range(WINDOW):
        f0, f1 = f1, f0+f1
    assert f1 > 4*MODULI[-1]
    a = read_digits(digits)
    assert len(a) == LENGTH and list(a[:4]) == [1, 1, 1, 2]
    print("digits", LENGTH, "cut index", LENGTH-WINDOW, "screened indices retained", len(rows))
    print("z row A+ G+ B+ A- G- B- lower C upper inv_low inv_exact inv_high all")
    for level in (6, 7, 8):
        hits = [scan(a, rows, level, row) for row in range(4)]
        if level == 7:
            print("through 19 (index, row)", sorted((i, r) for r in range(4) for i in hits[r]))


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 3:
        raise SystemExit("Run python divisor_sieve.py digits.txt screen.txt with assertions enabled")
    main(*sys.argv[1:])
