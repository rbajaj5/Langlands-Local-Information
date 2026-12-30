"""Independent finite group check. Use local matrix enumeration, no cross ratios."""
from array import array
from itertools import product
import sys

from frame_check import MODS, SIZE, RAYS, decode, line


def local_images(p, sign):
    """All local images of the ordered target tuple, encoded as a trie."""
    result = {}
    for a, b, c, d in product(range(p), repeat=4):
        if (a*d-b*c-sign) % p:
            continue
        branch = result
        for x, y in (RAYS if p != 4 else [(1, 3)]*4):
            u, v = a*x+b*y, c*x+d*y
            branch = branch.setdefault(line(u, v, p), {})
    return result


def audit(first, bound, sign):
    # Intersect bit sets of allowed next points, coordinate by coordinate.
    late = [decode(k) for k, t in enumerate(first) if not t or t > bound]
    if len(late) > 2700:
        raise ValueError("Choose a later cutoff")
    times = [t or float("inf") for t in first if not t or t > bound]
    masks = [{} for p in MODS]
    for k, pt in enumerate(late):
        for mask, t in zip(masks, pt):
            mask[t] = mask.get(t, 0) | (1 << k)

    def visit(tries, j, current):
        if j == 4:
            yield current
            return
        bits = (1 << len(late))-1
        for trie, mask in zip(tries, masks):
            bits &= sum(mask.get(t, 0) for t in trie)
            if not bits:
                return
        while bits:
            pos = bits & -bits
            bits -= pos
            k = pos.bit_length()-1
            children = [trie[t] for trie, t in zip(tries, late[k])]
            yield from visit(children, j+1, min(times[k], current))

    return sorted(visit([local_images(p, sign) for p in MODS], 0, float("inf")))


if __name__ == "__main__":
    first = array("I")
    with open(sys.argv[1], "rb") as f:
        first.fromfile(f, SIZE)
    for sign in (1, -1):
        print(sign, audit(first, 29000000, sign))
