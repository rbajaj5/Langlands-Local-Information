"""Construct denominator certificates for the three returns through prime 19."""
from math import gcd
import sys

from ultrafilter_check import RAYS, MODULI, read_digits


def transform(w, x, y):
    if w == (5, 3):
        return y, 2*y-x
    if w == (3, 5):
        return x, 2*x-y
    return x, y


def residue(w, M):
    odd = M//4
    return odd*(3*odd % 4) if w == (0, 1) else 3


def lift(M, c, h, P, q, P0, u):
    """Only residues modulo M*(M+h) are needed here. h is chosen beforehand."""
    D = M+h
    j = 0
    while gcd(u+q+j*M*(P0+P), D) != 1:
        j += 1
        if j == D:
            raise ValueError("Nonprimitive column sum")
    Q, U = q+j*M*P, u+j*M*P0
    s = M*U-h*Q
    r, rem = divmod(c*Q-P, M)
    if rem:
        raise ValueError("Expected a return")
    k = (P0+h*r-c*U)*pow(s, -1, D) % D
    assert (c*U-h*r-P0+k*s) % D == 0
    return j, k


def certificates(digits):
    M = 4*MODULI[7]
    modulus = M*(M-1)*(M+1)
    x, y, a, b = 1, 0, 0, 1
    print("index ray M D j k")
    for i, d in enumerate(digits, 1):
        x, y, a, b = a, b, (x+d*a) % modulus, (y+d*b) % modulus
        if (a+b) % 4:
            continue
        for w in RAYS:
            if (a*w[1]-b*w[0]) % (M//4):
                continue
            assert i >= 5
            # Last digit at least two means u/q < 1/2 at these indices.
            h = -1 if d >= 2 else 1
            j, k = lift(M, residue(w, M), h, *transform(w, a, b), *transform(w, x, y))
            print(i, w, M, M+h, j, k)


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 2:
        raise SystemExit("Use python mediant.py digits.txt with assertions on")
    certificates(read_digits(sys.argv[1]))
