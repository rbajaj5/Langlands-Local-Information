"""Finite tests for ULTRAFILTER.md. Input from certified_cf.c, with a_0 omitted."""
from array import array
from math import prod
import sys

RAYS = ((0, 1), (3, 1), (5, 3), (3, 5))
PRIMES = (3, 5, 7, 11, 13, 17, 19, 23)
MODULI = [prod(PRIMES[:j]) for j in range(len(PRIMES)+1)]


def read_digits(file):
    data = array("L")
    carry = b""
    with open(file, 'rb') as f:
        while chunk := f.read(1 << 20):
            parts = (carry + chunk).split()
            carry = b"" if chunk[-1:].isspace() else parts.pop()
            data.extend(map(int, parts))
    if carry:
        data.append(int(carry))
    if not data or min(data) < 1:
        raise ValueError("Expected a nonempty sequence of positive digits.")
    return data


def scan(a):
    # Separate (0,1) scan with 13 and 17 omitted. See OMISSIONS.md.
    relaxed = (3, 5, 7, 11, 19, 23, 29)
    relaxed_counts = [0]*len(relaxed)
    m = 4*MODULI[-1]*29
    x, y, u, v = 1, 0, 0, 1
    counts = [[0]*len(RAYS) for _ in MODULI]
    unions = [0]*len(MODULI)
    seen = [set() for _ in PRIMES]
    single = [[0]*len(RAYS) for _ in PRIMES]
    for i, digit in enumerate(a, 1):
        x,y,u,v = u,v,(x+digit*u)%m,(y+digit*v)%m
        if (u+v)%4 == 0:
            for j,p in enumerate(relaxed):
                if u%p:
                    break
                relaxed_counts[j] += 1
                if p >= 23:
                    print("omitting 13 and 17", i, "through", p)
            ds = (u, u-3*v, 3*u-5*v, 5*u-3*v)
            if i <= 65536:
                for j,p in enumerate(PRIMES):
                    seen[j].add(u*pow(v,-1,p)%p if v%p else p)
                    for k,d in enumerate(ds):
                        single[j][k] += d%p == 0
            deepest = 0
            for k,d in enumerate(ds):
                for j,Q in enumerate(MODULI):
                    if d%Q:
                        break
                    counts[j][k] += 1
                    if j > deepest:
                        deepest = j
                    if j >= 6:
                        print("hit", i, RAYS[k], Q, "column mod 4Q", u%(4*Q), v%(4*Q))
            for j in range(deepest+1):
                unions[j] += 1
        if i in (65536, 1<<20, 1<<22, 1<<23, len(a)):
            print("prefix", i, "unions", *unions)
            if i == 65536:
                assert unions == [10976,5500,1850,251,25,3,0,0,0]
                print("prime, number of distinct directions, individual ray counts")
                for j,p in enumerate(PRIMES):
                    assert len(seen[j]) == p+1
                    print(p,len(seen[j]),*single[j])
    print("omitting 13 and 17, cumulative (0,1)", relaxed, *relaxed_counts)
    print("Q, columns meeting at least one ray, counts in ray order", RAYS)
    for Q,n,c in zip(MODULI,unions,counts):
        print(Q,n,*c)


if __name__ == "__main__":
    if not __debug__ or len(sys.argv)!=2:
        raise SystemExit("Use python ultrafilter_check.py digits.txt with assertions on")
    scan(read_digits(sys.argv[1]))
