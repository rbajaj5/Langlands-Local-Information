"""Finite matrix checks for the three-block information experiment. Python 3.10+.

Each case is (field size p, matrix size n). Matrices are column-major
tuples. Only displayed small prime fields are used. No external packages.
"""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import log2, prod


def rank(x, p, n):
    """Column rank by elimination over the prime field."""
    basis = {}
    for j in range(n):
        v = list(x[j*n:(j+1)*n])
        for i in range(n):
            if not v[i]:
                continue
            if i not in basis:
                inv = pow(v[i], -1, p)
                basis[i] = [(a*inv) % p for a in v]
                break
            v = [(a-v[i]*b) % p for a,b in zip(v,basis[i])]
    return len(basis)


def triple_check(matrices, invertible, p):
    """Enumerate triples, retaining exactly A+B+C invertible."""
    size, good = len(matrices), len(invertible)
    pairs = [Counter(), Counter(), Counter()]
    for a, b, c in product(matrices, repeat=3):
        if tuple((i+j+k) % p for i,j,k in zip(a,b,c)) in invertible:
            for count, key in zip(pairs, ((a,b),(a,c),(b,c))):
                count[key] += 1
    for count in pairs:
        assert len(count) == size**2 and set(count.values()) == {good}
    # For each fixed C, every A and every B has exactly good partners.
    # Thus the conditional joint-to-product density ratio is size/good.
    print(f"  retained triples {size**2*good}/{size**3}; each pair count {good}")


def check(p, n):
    matrices = list(product(range(p), repeat=n*n))
    ranks = {x:rank(x,p,n) for x in matrices}
    invertible = {x for x in matrices if ranks[x] == n}
    size, good = len(matrices), len(invertible)
    assert good == prod(p**n-p**j for j in range(n))
    print(f"p={p}, n={n}, invertible {good}/{size}, pairs at fixed C {size*good}")

    # Uniform invertible matrices project to uniform full-rank column prefixes.
    for k in range(n+1):
        hist = Counter(x[:n*k] for x in invertible)
        assert len(hist) == prod(p**n-p**j for j in range(k))
        assert set(hist.values()) == {good//len(hist)}
        mass = Fraction(len(hist),p**(n*k))
        assert mass == prod(1-Fraction(1,p**j) for j in range(n-k+1,n+1))
        print(f"  prefix {k}: mass {mass}, cost {-log2(mass) if k else 0:.9f} bits")

    # Sum a nontrivial additive character of tr(D^t X) over X in GL_n.
    # The nonzero residue counts coincide. Their roots of unity sum to -1.
    # This gives an exact rational check without floating-point phases.
    histograms = {}
    multiplicity = Counter()
    for d,r in ranks.items():
        counts = [0]*p
        for x in invertible:
            counts[sum(i*j for i,j in zip(d,x)) % p] += 1
        assert len(set(counts[1:])) == 1
        observed = Fraction(counts[0]-counts[1],good)
        predicted = Fraction((-1)**r*p**(r*(r-1)//2),
                             prod(p**n-p**j for j in range(r)))
        assert observed == predicted
        assert histograms.setdefault(r,counts) == counts
        multiplicity[r] += 1
    assert set(histograms) == set(range(n+1))
    assert sum(multiplicity.values()) == size
    for r in range(n+1):
        h = histograms[r]
        print(f"  rank {r}: {multiplicity[r]} frequencies, histogram {h}, "
              f"mean {Fraction(h[0]-h[1],good)}")
    if size <= 81:
        triple_check(matrices,invertible,p)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled.")
    for case in ((2,2),(3,2),(2,3),(5,1),(17,1)):
        check(*case)
    print("All finite matrix checks passed.")
