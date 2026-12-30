"""Compute actual transformed digits at the rare returns in ULTRAFILTER.md §3."""
from math import gcd
import sys

from ultrafilter_check import RAYS, MODULI, read_digits


def scaled_floor(M, digits, tail=None):
    """Floor of M times a forward quotient or a reversed denominator ratio."""
    # In reverse order the expansion starts with a zero, omitted from digits.
    x, y, u, v = (1, 0, 0, 1) if tail is not None else (0, 1, 1, 0)
    for d in digits:
        x, y, u, v = u, v, x+d*u, y+d*v
        # The prefix puts the answer between two rational endpoints.
        a = M*u//v
        if a == M*(u+x)//(v+y):
            return a
    if tail is None:
        raise ValueError("Need more certified digits after this hit")
    # Exact final denominator ratio at the base of the backward recurrence.
    r, s = tail
    return M*(s*u+r*x)//(s*v+r*y)


def witness(digits, i, ray, M):
    """Given a hit at original index i, return h and the next digit of xi."""
    if i < 4 or list(digits[:4]) != [1, 1, 1, 2]:
        raise ValueError("Expected theta's positive digits starting at a_1 and i >= 4")
    # At i=3, q_2/q_3 for the transformed columns is 2/3, 2/3, 3/4 or 0.
    base = {(5, 3): (3, 4), (3, 5): (0, 1)}.get(ray, (2, 3))
    h = scaled_floor(M, (digits[j] for j in range(i-1, 2, -1)), base)
    a = h + scaled_floor(M, (digits[j] for j in range(i, len(digits))))
    return h, a


def report(digits):
    print("index ray Q h M+h a excess")
    m = 4*MODULI[-1]
    x, y, u, v = 1, 0, 0, 1
    for i, d in enumerate(digits, 1):
        x, y, u, v = u, v, (x+d*u)%m, (y+d*v)%m
        if (u+v)%4:
            continue
        for w, det in zip(RAYS, (u, u-3*v, 3*u-5*v, 5*u-3*v)):
            if det % MODULI[6]:
                continue
            P, q = {(5, 3): (v, 2*v-u), (3, 5): (u, 2*u-v)}.get(w, (u, v))
            for Q in MODULI[6:]:
                if det % Q:
                    break
                M = 4*Q
                c = Q*(3*Q%4) if w == (0, 1) else 3
                assert (P-c*q)%M == 0 and gcd(q, M) == 1
                h, a = witness(digits, i, w, M)
                assert 0 <= h < M and a >= M+h
                print(i, w, Q, h, M+h, a, a-(M+h))


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 2:
        raise SystemExit("Use python digit_witness.py digits.txt with assertions on")
    report(read_digits(sys.argv[1]))
