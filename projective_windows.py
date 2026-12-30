"""Exact checks for PROJECTIVE.md. Run after compiling window_weights.c."""

import sys
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from math import factorial, gcd, prod
from pathlib import Path
from subprocess import check_output

from order_tail import K, R, SCALE, ceil_div, odd_order, odd_sieve
from oscillation import convergents


def exp_lower(x, degree=11):
    assert x >= 0 or degree % 2
    return sum(F(x)**j / factorial(j) for j in range(degree + 1))


def directions(q, word):
    """Encode each primitive pair up to multiplication by a unit mod q."""
    if q == 1:
        return [0] * (len(word) + 2)
    a, b, x, y = 1, 0, 0, 1
    # First two labels are the normalized codes for (1,0) and (0,1).
    result = [0, q + 1]
    for digit in word:
        a, b, x, y = x, y, (a + digit*x) % q, (b + digit*y) % q
        j = 0
        while gcd(x + j*y, q) != 1:
            j += 1
        result.append(j*q + y*pow(x + j*y, -1, q) % q)
    return result


def height_bits(word):
    # Start both denominators at 1 for the
    # sharper spacing bound m_last / m_second.
    u, v = 1, 1
    for a in word:
        u, v = v, u + a*v
    return v.bit_length()


def cost(p):
    """The six-term upper bound from oscillation.cost over a common denominator."""
    # lcm(1,...,7) = 420. Horner expansion of sum 420*p**(6-j)/j.
    numerator = 420
    for j in range(2, 7):
        numerator = numerator*p + 420//j
    return ceil_div(SCALE*(numerator*(p-1) + 60), 420*p**6*(p-1))


def small_weights():
    factors = odd_sieve(K)
    groups = defaultdict(Counter)
    for p in range(5, K, 2):
        if factors[p//2]:
            continue
        h = d = odd_order(p, factors)
        while pow(2, d, p) != 1 or pow(3, d, p) != 1:
            d *= 2
        if h != d:
            groups[h][d//h] += cost(p)
    return groups


def prime_power_labels(q, p, word):
    """Same direction codes as directions(q, word), using one modular inverse."""
    # If p divides x, primitivity makes x+y a unit, so j is either 0 or 1.
    a, b, x, y = 1, 0, 0, 1
    result = [0, q+1]
    units = []
    product = 1
    for digit in word:
        a, b, x, y = x, y, (a+digit*x) % q, (b+digit*y) % q
        u = x if x % p else x+y
        units.append(u)
        result.append(product*y % q + (0 if u == x else q))
        product = product*u % q
    inverse = pow(product, -1, q)
    for i in range(len(units)-1, -1, -1):
        v = result[i+2]
        result[i+2] = inverse*v % q + (q if v >= q else 0)
        inverse = inverse*units[i] % q
    return result


def odd_labels(word, weights):
    """Partition by direction via CRT, reusing prime-power labels."""
    sieve = odd_sieve(K)
    groups = defaultdict(list)
    for h in weights:
        if h == 1:
            yield h, [0]*(len(word)+2)
            continue
        parts = []
        m = h
        while m > 1:
            p = sieve[m//2] or m
            q = 1
            while m % p == 0:
                m //= p
                q *= p
            parts.append(q)
        largest = max(parts)
        parts.remove(largest)
        groups[largest].append((h, parts))

    # All remaining prime powers are smaller than sqrt(K). Cache only
    # those that appear as secondary components of some h.
    needed = {q for rows in groups.values() for _, parts in rows for q in parts}

    def labels_for(q):
        return prime_power_labels(q, sieve[q//2] or q, word)

    cache = {q: labels_for(q) for q in needed}
    for q, rows in groups.items():
        labels = cache.get(q) or labels_for(q)
        for h, parts in rows:
            if parts:
                yield h, list(zip(labels, *(cache[k] for k in parts)))
            else:
                yield h, labels


def constant_total(n, digit, weights):
    """Count exactly on constant words using the first zero of the recurrence."""
    # The determinant of columns j steps apart has magnitude S_j with
    # S_0=0, S_1=1, S_{j+2}=digit*S_{j+1}+S_j. The first zero modulo
    # h is the projective period, since the transition is invertible.
    terms = [0, 1]
    while len(terms) <= n:
        terms.append(digit*terms[-1] + terms[-2])

    def period(q):
        return next((j for j in range(1, n+1) if terms[j] % q == 0), n+1)

    twos = {t: period(t) for t in {t for table in weights.values() for t in table}}
    total = 0
    for h, table in weights.items():
        step = period(h)
        top = ceil_div(n, step)
        for t, weight in table.items():
            choices = 3*t//2
            # Each h-class visits a cycle of length z(t)/gcd(z(t),step).
            # Only full cycles covering all choices require a subtraction.
            hits = top
            if top >= choices and twos[t] <= n and twos[t]//gcd(twos[t], step) == choices:
                hits -= top//choices
            total += hits*weight
    return total


def small_total(word, weights):
    # Maximize over the kernel line mod h, then minimize the excluded
    # identity count over refinements mod t (the 2-part of d).
    if word and word.count(word[0]) == len(word):
        return constant_total(len(word)+2, word[0], weights)
    two = {}
    total = 0
    for h, labels in odd_labels(word, weights):
        counts = Counter(labels)
        top = max(counts.values())
        for t, weight in weights[h].items():
            choices = 3*t//2
            hits = top
            if top >= choices:
                if t not in two:
                    two[t] = directions(t, word)
                fibers = defaultdict(Counter)
                for a, b in zip(labels, two[t]):
                    if counts[a] >= choices:
                        fibers[a][b] += 1
                hits = 0
                for a, size in counts.items():
                    row = fibers.get(a)
                    omit = min(row.values()) if row and len(row) == choices else 0
                    hits = max(hits, size - omit)
            total += hits*weight
    return total


def check_targets():
    for p in (17, 257):
        assert pow(3, (p-1)//2, p) == p-1 and pow(2, (p-1)//2, p) == 1
        assert 256 % (p-1) == 0
    for u in range(60):
        if gcd(u, 60) == 1:
            for p in (5, 7, 11):
                g = pow(3, u, p)*pow(2, -53*u, p) % p
                assert 60 % (p-1) == 0 and g != 1 and pow(g, 256, p) == 1
    for u in range(180):
        if gcd(u, 180) == 1:
            for p in (5, 7, 11, 37):
                g = pow(3, u, p)*pow(2, -53*u, p) % p
                assert 180 % (p-1) == 0 and g != 1 and pow(g, 256, p) == 1
    assert prod(F(p-1, p) for p in (5, 7, 11, 17, 37, 257)) < F(57, 100)
    for u in range(12):
        if gcd(u, 12) == 1:
            for p in (5, 7):
                g = pow(3, u, p)*pow(2, -2*u, p) % p
                assert 12 % (p-1) == 0 and g != 1 and pow(g, 256, p) == 1


def smooth_divisors(f, primes):
    rem = f // (f & -f)
    ds = [1]
    for p in primes:
        if p > rem:
            break
        if rem % p:
            continue
        old = ds[:]
        power = 1
        while rem % p == 0:
            power *= p
            rem //= p
            ds.extend(power*d for d in old)
    return ds, rem


def repeat_bound(n):
    """For the all-ones word, sum W(h) over odd divisors of F_1,...,F_(n-1)."""
    bound = 2**20
    split = 2**17
    assert F(2*split, 26*R) + 2*(1+14*F(694, 1000))/split < F(32, 100000)
    fib = [0, 1]
    while len(fib) < n:
        fib.append(fib[-1] + fib[-2])
    sieve = odd_sieve(bound)
    all_fib = prod(fib[1:])
    # Intersect each block of squarefree primes with the product in
    # one gcd. Only primes dividing the gcd can divide a Fibonacci term.
    primes = []
    for lo in range(3, bound, 1024):
        block = [q for q in range(lo, min(lo+1024, bound), 2) if not sieve[q//2]]
        common = gcd(all_fib, prod(block))
        if common > 1:
            primes.extend(q for q in block if common % q == 0)
    total = 0
    for f in fib[1:]:
        ds, rem = smooth_divisors(f, primes)
        for h in ds:
            total += min(320000000, ceil_div(SCALE*(3000+694*h.bit_length()), 1000*h))
        # Any missing divisor has a nontrivial factor from the rough part.
        t = rem.bit_length()//20
        assert (1+F(1, bound))**t-1 <= F(2*t, bound)
        reciprocal = sum(ceil_div(SCALE, d) for d in ds)
        total += ceil_div(reciprocal*(3000+694*f.bit_length())*2*t, 1000*bound)
    assert total < 6600000000*n
    print(f"Fibonacci repeat cost above R <= {total}/{SCALE} in total")


def main():
    # This certificate uses only the prefix ending at a_2808.
    digits, sizes = convergents(2808)
    examples = [
        ("observed", digits[2322:2809], 60, 144, F(585, 1000)),
        ("constructed", (([5, 5]+[1]*10+[3, 3]+[1]*10)*6)[2:], 60, 144, F(590, 1000)),
        ("ones", [1]*190, 6, 12, F(643, 1000)),
    ]
    check_targets()
    # First-hit and tail allowances. The estimate for p > exp(L) is an input.
    L = 10**7
    assert 3162**2 < L < exp_lower(17, 40)
    assert F(101, 100) * (F(4, 3162) + F(54*18, L)) < F(138, 100000)
    assert F(2*L, 31) < exp_lower(F(134, 10), 40)
    j = 2**22
    assert F(2*694*j, 31000) < exp_lower(F(122, 10), 40)
    assert F(4000, j) < F(1, 1000)
    data = [str(len(examples))]
    for _, word, *_ in examples:
        data.append(" ".join(map(str, [len(word)] + word)))
    # Only the final inequalities depend on both prime ranges. Let the
    # child handle the medium primes while Python works on the small ones.
    with ThreadPoolExecutor(max_workers=1) as pool:
        proc = pool.submit(check_output, [str(Path(sys.argv[1]).resolve())],
                           input="\n".join(data)+"\n", text=True)
        weights = small_weights()
        small_costs = [small_total(word, weights) for _, word, *_ in examples]
        raw = proc.result()
    primes, weight, *medium = map(int, raw.split())
    assert primes == 3951267 and len(medium) == len(examples)
    print(f"Medium primes={primes} eligible weight={weight} (units 1/{SCALE})")
    for (name, word, q, cover, high), med, small in zip(examples, medium, small_costs):
        n = len(word) + 2
        assert len(set(directions(q, word))) == cover
        primes = (5, 7, 17, 257) if q == 6 else (5, 7, 11, 17, 257)
        low = prod(F(p-1, p) for p in primes)
        bits = height_bits(word)
        core = F(small + med, SCALE*n)
        if q == 6:
            assert all(a == 1 for a in word)
            repeat_bound(n)
            core += F(66, 10000)
        else:
            core += F(13, 100)*F(694, 1000)*bits/n + F(9, 10000)
        if name == "observed":
            assert len(word) == 487 and bits <= 813 and small + med <= 174113000000000
            generic = (F(174113, 1000) + F(13, 100)*F(694, 1000)*813 + F(134, 10))/489
            assert high < exp_lower(-generic-F(228, 100000))
            assert sizes[2808] == 4758
            assert F(8*4758*694, 31000) < exp_lower(F(675, 100), 40)
            actual = core + F(675, 100*n) + F(3, 2**4757)
            assert actual < F(520761, 10**6)
            assert F(594, 1000) < exp_lower(-actual)
            print("Observed window 2320..2808 alone: 4758 final bits, high > 0.594"
                  " without uniform tail")
        upper = core + F(134, 10*n) + F(138, 100000)
        assert low < high < exp_lower(-upper)
        # Alternative for aligned collections with log(m_last)/S <= 1000.
        assert core + F(122, 10*n) + F(1, 1000) < upper
        rounded = (upper.numerator*10**6 + upper.denominator-1)//upper.denominator
        print(f"{name}: {n-2} digits, {n} columns, {cover} classes mod {q}, bits={bits}")
        print(f"  small={small} medium={med} mean_cost<{rounded}/1000000")
        print(f"  low <= {low}, high > {high}")


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 2:
        raise SystemExit("Run without -O: python projective_windows.py ./window_weights")
    main()
