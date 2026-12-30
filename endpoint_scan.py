"""Exact endpoint and ordinary-convergent candidates for ULTRAFILTER section 3."""
from itertools import chain
from math import gcd
import sys

from digit_witness import scaled_floor, witness
from ultrafilter_check import MODULI, RAYS, read_digits


def probe(a, i, t, p, q, levels):
    for w, det in zip(RAYS, (p, p-3*q, 3*p-5*q, 3*q-5*p)):
        if det % levels[0] or (i == 3 and t == 1 and w == (3, 5)):
            continue
        P, d = {(5, 3): (q, 2*q-p), (3, 5): (p, 2*p-q)}.get(w, (p, q))
        for Q in levels:
            if det % Q:
                break
            M = 4*Q
            c = Q*(3*Q % 4) if w == (0, 1) else 3
            assert (P-c*d) % M == 0 and gcd(d, M) == 1
            if t:
                base = {(5, 3): (3, 4), (3, 5): (0, 1)}.get(w, (2, 3))
                rev = (a[j] for j in range(i-1, 2, -1))
                h = scaled_floor(M, chain([t], rev), base)
                fwd = (a[j] for j in range(i+1, len(a)))
                digit = h + scaled_floor(M, chain([0, a[i]-t], fwd))
            else:
                h, digit = witness(a, i, w, M)
            assert 0 <= h < M and (digit >= M+h) == (t == 0)
            if digit >= M:
                yield i, t, w, M, h, digit


def scan(a, stop=None, levels=MODULI[-2:]):
    """Test completed steps through stop. The odd products form a divisibility chain."""
    # Start at column 3. The only earlier strict intermediate in the four
    # slopes is 1/2 for 1/(2-theta). At step 4 the (3,5) semi has d=1.
    assert list(a[:4]) == [1, 1, 1, 2]
    x, y, p, q = 1, 2, 2, 3
    m = 4*levels[-1]
    if stop is None:
        stop = len(a)
    for i in range(3, stop):
        b = a[i]
        r, s = (x+b*p) % m, (y+b*q) % m
        if b >= 2 and not (x+y+p+q) % 4:
            yield from probe(a, i, 1, x+p, y+q, levels)
        if b > 2 and not (r+s-p-q) % 4:
            yield from probe(a, i, b-1, r-p, s-q, levels)
        if not (r+s) % 4:
            yield from probe(a, i+1, 0, r, s, levels)
        x, y, p, q = p, q, r, s


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 2:
        raise SystemExit("Use python endpoint_scan.py digits.txt with assertions on")
    print("i t ray M h digit digit-M digit-M-h")
    for i, t, w, M, h, digit in scan(read_digits(sys.argv[1])):
        print(i, t, w, M, h, digit, digit-M, digit-M-h, flush=True)
