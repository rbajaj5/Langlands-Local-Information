"""Exact fiber counts and matrix repair checks. Python 3.10+, standard library."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import log2, prod

from langcheck import rank


def fiber_losses(good, p, n):
    """Count completions of every nonempty subset of each column of U.

    Translating by the other matrices identifies these fibers with the
    single-coordinate fibers of the accepted law. Weight each fiber by
    its size because U is uniform among accepted matrices.
    """
    losses = {}
    for j in range(n):
        for r in range(1, n + 1):
            for rows in combinations(range(n), r):
                hidden = tuple(j*n + i for i in rows)
                visible = [i for i in range(n*n) if i not in hidden]
                fibers = defaultdict(list)
                for u in good:
                    fibers[tuple(u[i] for i in visible)].append(tuple(u[i] for i in hidden))
                sizes = Counter(map(len, fibers.values()))
                full, restricted = p**r, p**r - p**(r-1)
                assert set(sizes) <= {full, restricted}
                mass = restricted * sizes[restricted]
                loss = Fraction(mass, len(good))  # in units of log2(p/(p-1))
                assert loss == Fraction(p**n - p**(n-r), p**n - 1)
                losses[j, rows] = loss
                # Resample uniformly inside the fiber. Check the two-step
                # displacement law on every shift, including zero.
                shifts = Counter()
                for fiber in fibers.values():
                    weight = Fraction(1, len(good)*len(fiber))
                    for a, b in product(fiber, repeat=2):
                        shift = tuple((y-x) % p for x, y in zip(a, b))
                        shifts[shift] += weight
                rho2 = Fraction(p**(n-r), (p-1)*(p**n - 1))
                for shift in product(range(p), repeat=r):
                    assert shifts[shift] == (1-rho2)/full + rho2*(not any(shift))
    return losses


def add(v, w, p):
    return tuple((a + b) % p for a, b in zip(v, w))


def extend(space, v, p):
    return {add(w, tuple(t*a for a in v), p) for w in space for t in range(p)}


def repair_cost(good, p, n):
    """Propagate the output law and expected number of changed entries."""
    vectors = list(product(range(p), repeat=n))
    zero = (0,)*n
    law = {(): Fraction(1)}
    cost = Fraction(0)
    for j in range(n):
        updated = Counter()
        for prefix, mass in law.items():
            span = {zero}
            for i in range(j):
                span = extend(span, prefix[i*n:(i+1)*n], p)
            # Extend the span to the whole space using standard basis vectors.
            whole, complement = span, {zero}
            for i in range(n):
                e = tuple(int(i == k) for k in range(n))
                if e not in whole:
                    whole = extend(whole, e, p)
                    complement = extend(complement, e, p)
            assert span & complement == {zero}
            assert len(span) == p**j and len(complement) == p**(n-j)
            for v in vectors:
                shifts = complement - {zero} if v in span else {zero}
                weight = mass / (len(vectors)*len(shifts))
                for shift in shifts:
                    new = add(v, shift, p)
                    assert new not in span
                    updated[prefix + new] += weight
                    cost += weight * sum(x != 0 for x in shift)
        law = updated
    assert set(law) == good and set(law.values()) == {Fraction(1, len(good))}
    expected = Fraction(p-1, p)*sum(Fraction(k, p**k - 1) for k in range(1, n+1))
    assert cost == expected
    return cost


def check(p, n):
    ranks = {u: rank(u, p, n) for u in product(range(p), repeat=n*n)}
    good = {u for u, r in ranks.items() if r == n}
    delta = Fraction(len(good), len(ranks))
    assert delta == prod(1 - Fraction(1, p**k) for k in range(1, n+1))
    losses = fiber_losses(good, p, n)
    columns = sum(losses[j, tuple(range(n))] for j in range(n))
    entries = sum(losses[j, (i,)] for j in range(n) for i in range(n))
    assert columns == n
    assert entries == n*n * Fraction((p-1)*p**(n-1), p**n - 1)
    tc, h = -log2(delta), log2(Fraction(p, p-1))
    print(f"p={p} n={n} subsets={len(losses)} TC={tc:.9f} bits")
    for m in (2, 3):  # fixed middle, then full triple
        print(f"  matrices={m} DTC in bits by matrix={(m-1)*tc:.9f} "
              f"column={m*columns*h-tc:.9f} entry={m*entries*h-tc:.9f}")
    nullity = Fraction(sum(n - r for r in ranks.values()), len(ranks))
    cost = repair_cost(good, p, n)
    assert 1 - delta <= nullity <= cost <= Fraction(p, (p-1)**2)
    print(f"  mean nullity={nullity} mean changed entries={cost}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled.")
    for case in ((2, 2), (3, 2), (2, 3), (5, 1), (17, 1)):
        check(*case)
    print("All coordinate and repair checks passed.")
