"""Check all invertible starting frames via their images of the four rays."""
from array import array
from collections import defaultdict
from math import prod
from itertools import product
import sys

from ultrafilter_check import RAYS

MODS = (4, 3, 5, 7, 11, 13, 17)
RADICES = (6, 4, 6, 8, 12, 14, 18)
SIZE = prod(RADICES)


def decode(k):
    out = []
    for d in reversed(RADICES):
        k, r = divmod(k, d)
        out.append(r)
    return tuple(reversed(out))


def line(x, y, p):
    if p == 4:
        return x*y % 4 if y % 2 else 4 + (y % 4)//2
    return x*pow(y, -1, p) % p if y % p else p


def col(t, p):
    if p == 4:
        return (t, 1) if t < 4 else (1, 2*(t-4))
    return (t, 1) if t != p else (1, 0)


def det(x, y):
    return x[0]*y[1]-x[1]*y[0]


def character(a, b, c, p):
    """Square class of the transformation sending the source triple to a,b,c."""
    x, y, z = (col(t, p) for t in (a, b, c))
    u, v, w = RAYS[0], RAYS[1], RAYS[3 if p == 5 else 2]
    value = det(u, v)*det(v, w)*det(w, u)*det(x, y)*det(y, z)*det(z, x)
    return pow(value, (p-1)//2, p)


def fourth(a, b, c, p):
    """Unique fourth image modulo p>=7. Inputs are pairwise distinct."""
    x, y, z = (col(t, p) for t in (a, b, c))
    j, k = 5*det(x, y), 4*det(x, z)
    return line(j*z[0]-k*y[0], j*z[1]-k*y[1], p)


def signs(r):
    """Possible determinant signs of a frame realizing this ordered quadruple."""
    a, b, c, d = r
    out = {1, -1}
    for j, p in enumerate(MODS[2:], 2):
        chi = character(a[j], b[j], d[j] if p == 5 else c[j], p)
        out = {s for s in out if pow(s, (p-1)//2, p) == chi}
    return out


def quadruples(points):
    """All PGL images of RAYS in points, with the common line mod 4."""
    by3, by5, bytail = defaultdict(list), defaultdict(list), defaultdict(list)
    for r in points:
        by3[r[0], r[1]].append(r)
        by5[r[0], r[2]].append(r)
        bytail[r[:2]+r[3:]].append(r)
    for a in points:
        for b in by3[a[0], a[1]]:
            if any(x == y for x, y in zip(a[2:], b[2:])):
                continue
            for c in by5[a[0], a[2]]:
                if c[1] == a[1] or any(z in (x, y) for x, y, z in zip(a[3:], b[3:], c[3:])):
                    continue
                rest = tuple(fourth(x, y, z, p) for x, y, z, p in
                             zip(a[3:], b[3:], c[3:], MODS[3:]))
                for d in bytail.get(a[:2]+rest, ()):
                    if d[2] not in (a[2], b[2]):
                        yield a, b, c, d


def obstruction(r, sign):
    """Construct an actual starting matrix taking r back to the four targets."""
    m = prod(MODS)
    answer = [0]*4
    for j, p in enumerate(MODS):
        z = [col(t[j], p) for t in r]
        goal = [3]*4 if p == 4 else [line(*w, p) for w in RAYS]
        def works(mat):
            a, b, c, d = mat
            if (a*d-b*c-sign) % p:
                return False
            return all(line(a*x+b*y, c*x+d*y, p) == t for (x, y), t in zip(z, goal))
        found = next(mat for mat in product(range(p), repeat=4) if works(mat))
        mult = (m//p)*pow(m//p, -1, p)
        answer = [(a+mult*b) % m for a, b in zip(answer, found)]
    return tuple(answer)


def report(first, start):
    print("index range begins at 1, initial cutoff", start)
    print("local coordinates", MODS)
    print("classes", SIZE, "unseen at end", first.count(0))
    late = {decode(k): t for k, t in enumerate(first) if not t or t > start}
    print("unseen at cutoff", len(late))
    if len(late) > 2700:
        raise ValueError("Use a larger cutoff to keep the triple search small")
    best = {s: (0, None) for s in ("GL", "+", "-", "both")}
    counts = {s: 0 for s in best}
    for r in quadruples(late):
        chars = signs(r)
        groups = ["GL"]
        if 1 in chars:
            groups.append("+")
        if -1 in chars:
            groups.append("-")
        if chars:
            groups.append("both")
        hit = min((late[z] for z in r if late[z]), default=float("inf"))
        for s in groups:
            counts[s] += 1
            if hit > best[s][0]:
                best[s] = hit, r
    for s, (t, r) in best.items():
        print("group", s, "quadruples at cutoff", counts[s])
        if r is None:
            print("already forced by cutoff")
        else:
            print("first forcing prefix", t if t != float("inf") else "beyond sample", "last obstruction", *r)
            print("first visits in ray order (0 means absent)", *(late[z] for z in r))
            if s in ("+", "-"):
                print("starting matrix in row order", obstruction(r, 1 if s == "+" else -1))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("python frame_check.py first.bin cutoff")
    first = array("I")
    if first.itemsize != 4:
        raise SystemExit("Expected 32-bit unsigned int")
    with open(sys.argv[1], "rb") as file:
        first.fromfile(file, SIZE)
        if file.read(1):
            raise ValueError("Unexpected trailing data")
    report(first, int(sys.argv[2]))
