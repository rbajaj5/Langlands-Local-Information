"""Largest subset with compatible prefix and suffix balls, Python 3.10+.

The first switch is bit 0 of an integer mask. The two trees read the bits
in opposite directions. All calculations use exact counts.
"""

from collections import Counter
from functools import cache


def _choices(i, j, mask):
    """The free interval is [i,j). Outside bits are fixed as in mask."""
    left, right = 1 << i, 1 << (j-1)
    # Both ends vary. Their two bipartitions must agree up to a swap.
    yield ((i+1, j-1, mask), (i+1, j-1, mask | left | right))
    yield ((i+1, j-1, mask | left), (i+1, j-1, mask | right))
    # A constant end creates no split. Drop just that end and proceed.
    for b in (0, 1):
        yield ((i+1, j, mask | b*left),)
        yield ((i, j-1, mask | b*right),)


def optimum(flags):
    """Return one largest compatible subset as a tuple of accepted mask IDs.

    flags[x] is 0 or 1 on the full cube. At most (s+1)*2**s distinct
    nonempty-interval states suffice for s switches.
    """
    s = len(flags).bit_length()-1
    if s < 0 or len(flags) != 1 << s or any(v not in (0, 1) for v in flags):
        raise ValueError("Need one binary flag per mask on a complete cube")

    def leaves(i, j, mask):
        return (mask,) if i == j else (mask, mask | (1 << i))

    def score(children):
        return sum(size(*child) for child in children)

    @cache
    def size(i, j, mask):
        if j-i <= 1:
            return sum(flags[x] for x in leaves(i, j, mask))
        return max(map(score, _choices(i, j, mask)))

    def recover(i, j, mask):
        if j-i <= 1:
            yield from (x for x in leaves(i, j, mask) if flags[x])
            return
        for child in max(_choices(i, j, mask), key=score):
            yield from recover(*child)

    best = size(0, s, 0)
    witness = tuple(sorted(recover(0, s, 0)))
    size.cache_clear()
    assert len(set(witness)) == len(witness) == best
    assert all(flags[x] for x in witness) and compatible(witness, s)
    return witness


def compatible(masks, s):
    """Independently compare every prefix ball with every suffix ball."""
    front, back = {}, {}
    for index, x in enumerate(masks):
        for depth in range(1, s+1):
            a = depth, x & ((1 << depth)-1)
            b = depth, x >> (s-depth)
            front[a] = front.get(a, 0) | (1 << index)
            back[b] = back.get(b, 0) | (1 << index)
    return all((a & b) in (0, a, b)
               for a in set(front.values()) for b in set(back.values()))


def check_tiny():
    """Try every possible support and every possible subfamily through s=3."""
    tested = 0
    for s in range(4):
        n = 1 << s
        sets = [frozenset(x for x in range(n) if (bits >> x) & 1)
                for bits in range(1 << n)]
        good = [xs for xs in sets if compatible(xs, s)]
        for support in sets:
            flags = bytes(x in support for x in range(n))
            expected = max(len(xs) for xs in good if xs <= support)
            assert len(optimum(flags)) == expected
            tested += 1
    print(f"Brute force and dynamic programming agree on {tested} supports.")


def report(params, expected):
    from switch_cases import accepted

    flags = accepted(*params)
    s = len(flags).bit_length()-1
    witness = optimum(flags)
    cap = 1 << ((s+1)//2)
    ends, groups = Counter(), Counter()
    for x, keep in enumerate(flags):
        if keep:
            ends[x & 1, x >> (s-1)] += 1
            group = (x ^ int(f"{x:0{s}b}"[::-1], 2)) & ((1 << (s//2))-1)
            groups[group] += 1
    assert max(groups.values()) <= len(witness) <= cap
    assert len(witness) == expected
    print(f"(m, ell, b) = {params}  s={s}  accepted={sum(flags)}/{len(flags)}")
    print("  Endpoint counts", *(f"{a}{b}={ends[a,b]}" for a, b in sorted(ends)))
    print(f"  Best fixed-XOR group={max(groups.values())}  "
          f"optimum={len(witness)}  full cube cap={cap}")
    print("  Optimal masks in decimal, first switch in the low bit")
    for i in range(0, len(witness), 12):
        print("   ", *witness[i:i+12])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    check_tiny()
    report((27, 17, 16), 16)
    report((46, 29, 4), 240)
