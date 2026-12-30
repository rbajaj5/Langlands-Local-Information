"""Certify the minimum arithmetic error in LOG_RETURN.md. Python 3.10+."""
from array import array
from fractions import Fraction as F
import sys

WINDOW = 64
SCALE = 10**17


def cylinder(digits, finite=False):
    """Endpoints for [0; digits, ...], or the exact rational if finite."""
    u, p, v, q = 1, 0, 0, 1
    for digit in digits:
        u, p, v, q = p, u+digit*p, q, v+digit*q
    left = F(p, q)
    right = left if finite else F(p+u, q+v)
    return min(left, right), max(left, right)


def error(x, tail, past):
    """Enclose |tail-x| / (1 + past*tail), allowing a shared endpoint."""
    a, b = x
    c, d = tail
    u, v = past
    return max(0, c-b, a-d) / (1+v*d), max(d-a, b-c) / (1+u*c)


def floor_exponent(digits, stop):
    """Integer e for which q_stop >= 2**e, using blocks of 128 digits."""
    exponent = 0
    for i in range(0, stop, 128):
        prev, cur = 0, 1
        for digit in digits[i:min(i+128, stop)]:
            prev, cur = cur, prev+digit*cur
        exponent += cur.bit_length()-1
    return exponent


def search(b):
    """b is the positive digit string of x, indexed from zero in Python."""
    if len(b) <= 2*WINDOW or list(b[:5]) != [1, 2, 3, 1, 5]:
        raise ValueError("Expected at least 129 digits of the changed prefix")
    stop = len(b)-WINDOW
    x = cylinder(b[:WINDOW])
    left, right = cylinder(b[:5])
    # All tails outside this cylinder and all nonconvergent candidates.
    bound = min((x[0]-left)/2, (right-x[1])/2, F(1, 10))
    if not bound > 0:
        raise ArithmeticError("insufficient initial precision")
    candidates = [[], []]
    for k in range(2, stop+1):
        if b[k] != 1 or b[k+1] != 2 or b[k+2] != 3 or b[k+3] != 1 or b[k+4] != 5:
            continue
        t = cylinder(b[k:k+WINDOW])
        r = cylinder(b[max(0, k-WINDOW):k][::-1], finite=k <= WINDOW)
        lo, hi = error(x, t, r)
        candidates[k % 2].append((hi, lo, k))
    for parity, items in enumerate(candidates):
        if not items:
            raise ArithmeticError("no candidate of this parity")
        hi, lo, k = min(items)
        other = min((low for _, low, j in items if j != k), default=bound)
        if not 0 < lo <= hi < min(bound, other):
            raise ArithmeticError("range or precision insufficient to isolate minimum")
        yield parity, len(items), k, lo, hi


def read_digits(source):
    """Read a_1,...,a_N. A digit outside unsigned 32-bit range raises."""
    digits = array('I')
    carry = b''
    while block := source.read(1 << 20):
        parts = (carry+block).split()
        carry = parts.pop() if not block[-1:].isspace() else b''
        digits.extend(map(int, parts))
    if carry:
        digits.append(int(carry))
    if 0 in digits or list(digits[:4]) != [1, 1, 1, 2]:
        raise ValueError("expected positive digits starting at a_1")
    del digits[:3]
    digits[0] = 1
    return digits


if __name__ == "__main__":
    b = read_digits(sys.stdin.buffer)
    stop = len(b)-WINDOW
    print("original digits", len(b)+3, "last shift", stop)
    print("power-of-two lower bound exponent", floor_exponent(b, stop))
    for parity, count, k, lo, hi in search(b):
        print("parity", parity, "candidates", count, "shift", k, "a5 copy at", k+5)
        print("minimum times", SCALE, "between", int(lo*SCALE), "and", int(hi*SCALE)+1)
