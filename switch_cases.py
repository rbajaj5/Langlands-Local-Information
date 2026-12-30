"""Two finite exchange families. Each mask's low bit is the first switch.

The definition follows the pinned scalar verifier linked in GLUING.md.
Rebuild the constant and each slope from actual parity words, then use
the affine numerator formula for fast enumeration. Standard library only.
"""

from math import gcd

CASES = ((27, 17, 16), (46, 29, 4))


def accepted(m, ell, b):
    """Return one byte per mask indicating the prescribed denominator."""
    if (m, ell, b) not in CASES:
        raise ValueError("Only the two documented examples are supported")
    heights = [(i * ell + m - 1) // m for i in range(m + 1)]
    base = [y - x for x, y in zip(heights, heights[1:])]
    positions = [i - 1 for i in range(1, m) if 0 < 25 * (-ell*i % m) < 9*m]
    marker = positions.pop(len(positions) // 2)
    assert all(base[i:i+2] == [0, 1] for i in positions + [marker])
    s = len(positions)
    x, y = 3**ell, 2**m
    period = abs(y**(3*b) - x**(3*b))
    mult = (x*x + x*y + y*y) * abs(x**b - y**b)
    target = abs(x**b - y**b) // abs(x - y)
    factor, rem = divmod(period, mult)
    assert rem == 0 and gcd(6, mult) == 1

    def numerator(mask):
        result = 0
        for j in range(3*b):
            cell = base.copy()
            if j % b in (1, 2):
                for k, start in enumerate(positions):
                    if ((mask >> k) & 1) == (j % b == 1):
                        cell[start:start+2] = [1, 0]
            if j % 3 == 0:
                cell[marker:marker+2] = [1, 0]
            for i, bit in enumerate(cell):
                if bit:
                    result = 3*result + (1 << (j*m + i))
        z, remainder = divmod(result, factor)
        assert not remainder
        return z

    z0 = numerator(0)
    nums = [z0]
    for k, start in enumerate(positions):
        step = numerator(1 << k) - z0
        assert step == -(x*x + x*y + y*y)*y*x**(b-3)*(x-y)*2**start*3**sum(base[start+2:])
        assert gcd(step, target) == 1
        nums += [z + step for z in nums]
    assert nums[-1] == numerator((1 << s) - 1)
    small = abs(x-y)
    while gcd(small, x*x + x*y + y*y) > 1:
        small //= gcd(small, x*x + x*y + y*y)
    fixed = gcd(small, z0)
    flags = bytes(gcd(z, target) == 1 for z in nums)
    assert all((gcd(z, mult) == fixed) == bool(ok) for z, ok in zip(nums, flags))
    return flags
