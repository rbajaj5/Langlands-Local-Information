"""Exact covariance and distance checks for the two-tree acceptance field.

Two fair proposals share i initial and j final switches and independently
redraw the rest. They may match beyond those switches. The kernel is for
the acceptance indicators, before any rejection. Use Python 3.10 or newer.
"""

from collections import Counter
from fractions import Fraction
from itertools import product

from switch_cases import CASES, accepted


def depths(r, t):
    return product(range(r + 1), range(t + 1))


def by_fibers(flags, r, t):
    """Normalized Var(E[f | first i, last j]) from exterior cell counts."""
    n = len(flags)
    good = [mask for mask, yes in enumerate(flags) if yes]
    a = len(good)
    kernel = {}
    for i, j in depths(r, t):
        exposed = ((1 << i) - 1) | (((1 << j) - 1) << (r + t - j))
        counts = Counter(mask & exposed for mask in good)
        squares = sum(c*c for c in counts.values())
        kernel[i, j] = Fraction((squares << (i + j)) - a*a, a*(n - a))
    return kernel


def walsh_masses(flags, r, t):
    """Group nonconstant Walsh energy by deepest switch on each path."""
    w = list(flags)
    for k in range(r + t):
        step = 1 << k
        for m in range(len(w)):
            if not m & step:
                x, y = w[m], w[m | step]
                w[m], w[m | step] = x + y, x - y
    weights = Counter()
    for mask in range(1, len(w)):
        i = (mask & ((1 << r) - 1)).bit_length()
        right = mask >> r
        j = t + 1 - (right & -right).bit_length() if right else 0
        weights[i, j] += w[mask]**2
    total = w[0]*(len(w) - w[0])
    assert weights.total() == total
    return {key: Fraction(weights[key], total) for key in depths(r, t)}


def increments(kernel):
    """Mixed differences, including masses on the two axes."""
    masses = {(i, j): value - kernel.get((i-1, j), 0)
              - kernel.get((i, j-1), 0) + kernel.get((i-1, j-1), 0)
              for (i, j), value in kernel.items()}
    assert min(masses.values()) >= 0 and sum(masses.values()) == 1
    return masses


def terminal_gap(flags, r):
    """Cross-check the last elbow using the two switches at the cut."""
    a, n = sum(flags), len(flags)
    left, right = 1 << (r-1), 1 << r
    u, v, both = (sum(yes * flags[m ^ flip] for m, yes in enumerate(flags))
                  for flip in (left, right, left | right))
    return Fraction(n*(a - both - abs(u-v)), 4*a*(n - a))


def nearest(kernel, r, t):
    """Elbows bound the sup error below. Check a matching construction."""
    envelope = {(i, j): min(kernel[i, t], kernel[r, j]) for i, j in kernel}
    gaps = {key: envelope[key] - value for key, value in kernel.items()}
    assert min(gaps.values()) == 0
    witness = max(gaps, key=gaps.get)
    radius = gaps[witness] / 2
    fitted = {key: max(Fraction(0), x - radius) for key, x in envelope.items()}
    fitted[r, t] = Fraction(1)
    increments(fitted)
    assert max(abs(fitted[key] - kernel[key]) for key in kernel) == radius
    # The meet identity implies the ultrametric inequality on every triple.
    for (i, j), (a, b) in product(fitted, repeat=2):
        assert fitted[min(i, a), min(j, b)] == min(fitted[i, j], fitted[a, b])
    return gaps, witness, radius


def check(flags):
    s = len(flags).bit_length() - 1
    assert len(flags) == 1 << s and s >= 2 and set(flags) == {0, 1}
    r, t = s // 2, s - s // 2
    kernel = by_fibers(flags, r, t)
    assert kernel[0, 0] == 0 and kernel[r, t] == 1
    assert increments(kernel) == walsh_masses(flags, r, t)
    gaps, witness, radius = nearest(kernel, r, t)
    terminal = terminal_gap(flags, r)
    assert terminal == gaps[r-1, t-1]
    return (r, t), terminal, witness, gaps[witness], radius


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    for case in CASES:
        flags = accepted(*case)
        split, terminal, witness, gap, radius = check(flags)
        print(f"case={case} accepted={sum(flags)}/{len(flags)} split={split}")
        print(f"  terminal={terminal} ({float(terminal):.9f})")
        print(f"  max={gap} ({float(gap):.9f}) at {witness}")
        print(f"  sup distance={radius} ({float(radius):.9f})")
    print("All two-tree covariance and ultrametric distance checks passed.")
