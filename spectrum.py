"""Exact small finite-field checks for AUSTIN.md. Python 3.10+, standard library.

Work directly with allowed completions for each suffix of the total matrix.
No floating-point Fourier transform, eigensolver or random sampling is used.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import log2, prod

from langcheck import rank


def frame_count(p, n, r):
    """Ordered independent r-tuples in F_p^n."""
    return prod(p**n - p**i for i in range(r))


def local_value(p, r):
    return prod((Fraction(p**j, p**j - 1) for j in range(1, r + 1)), start=Fraction(1))


def matrix_rank(d, p, n):
    """Pad the column-major rectangular matrix by zero columns."""
    return rank(d + (0,) * (n*n - len(d)), p, n)


def check_spectrum(p, n, r, good):
    # For a block of r free columns the remaining data specify a suffix
    # and a translation. Translation only changes the Fourier phase.
    size = p**(n*r)
    groups = defaultdict(list)
    for u in good:
        groups[u[n*r:]].append(u[:n*r])
    counts = {len(xs) for xs in groups.values()}
    assert len(counts) == 1
    allowed = counts.pop()
    assert len(groups) == frame_count(p, n, n-r)
    assert Fraction(size, allowed) == local_value(p, r)

    # Draw two independent completions at the same suffix. Each difference
    # has a recorded multiplicity. This is the law of the increment in
    # condition-on-the-rest and redraw, i.e. the kernel T* T.
    differences = Counter()
    for xs in groups.values():
        for x, y in product(xs, repeat=2):
            differences[tuple((a-b) % p for a, b in zip(x, y))] += 1
    total = differences.total()
    assert total == len(good)*allowed

    mass = Counter()
    multiplicities = Counter()
    largest = Fraction(0)
    for d in product(range(p), repeat=n*r):
        hist = [0]*p
        for shift, count in differences.items():
            hist[sum(a*b for a, b in zip(shift, d)) % p] += count
        # Common count for every nonzero phase, whose roots sum to -1.
        assert len(set(hist[1:])) == 1
        measured = Fraction(hist[0]-hist[1], total)
        t = matrix_rank(d, p, n)
        predicted = Fraction(1, prod((p**(n-i)-1)*(p**(r-i)-1) for i in range(t)))
        assert measured == predicted
        multiplicities[t] += 1
        mass[t] += measured
        if t:
            largest = max(largest, measured)

    assert largest == Fraction(1, (p**n-1)*(p**r-1))
    cumulative = Fraction(0)
    for t in range(r+1):
        assert multiplicities[t]*frame_count(p, t, t) == (
            frame_count(p, n, t)*frame_count(p, r, t)
        )
        cumulative += mass[t]
        assert cumulative == local_value(p, t)
    assert mass[1] == Fraction(1, p-1)
    assert cumulative == Fraction(size, allowed)
    amounts = " ".join(str(mass[t]) for t in range(1, r+1))
    print(f"p={p} n={n} r={r}  frequencies={size}  rho^2={largest}  "
          f"rank masses=[{amounts}]  L_r={cumulative}")


def information(weights, project):
    """Entropy of a projection from its exact counts, returned in bits."""
    counts = Counter()
    for x, w in weights.items():
        counts[project(x)] += w
    total = counts.total()
    return sum((v/total)*log2(total/v) for v in counts.values())


def check_entropies(p, n, k, good):
    """Explicitly count tuples for k=2,3,4 with a fixed offset."""
    alphabet = list(product(range(p), repeat=n*n))
    zero = (0,)*(n*n)
    offsets = alphabet if k == 2 else [zero]
    for offset in offsets:
        law = {xs: 1 for xs in product(alphabet, repeat=k)
               if tuple((a+sum(v)) % p for a, v in zip(offset, zip(*xs))) in good}
        assert len(law) == len(alphabet)**(k-1)*len(good)
        joint = information(law, lambda xs: xs)
        singles = [information(law, lambda xs: xs[i]) for i in range(k)]
        rest = [information(law, lambda xs: xs[:i]+xs[i+1:]) for i in range(k)]
        tc = sum(singles) - joint
        dtc = joint - sum(joint-h for h in rest)
        expected = log2(local_value(p, n))
        assert abs(tc - expected) < 1e-10
        assert abs(dtc - (k-1)*expected) < 1e-10
        assert all(abs(h-(k-1)*log2(len(alphabet))) < 1e-10 for h in rest)
    print(f"p={p} n={n} k={k}  offsets={len(offsets)}  "
          f"TC={tc:.9f}  DTC={dtc:.9f} bits")


def main():
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    for p, n in [(2, 2), (2, 3), (3, 2), (5, 1), (17, 1)]:
        good = {x for x in product(range(p), repeat=n*n) if rank(x, p, n) == n}
        for r in range(1, n+1):
            check_spectrum(p, n, r, good)
        if (p, n) == (2, 2):
            for k in (2, 3, 4):
                check_entropies(p, n, k, good)
    print("All finite spectrum and whole-matrix entropy checks passed.")


if __name__ == "__main__":
    main()
