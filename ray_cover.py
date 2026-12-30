"""Check the projective covers in COVER.md. Standard library, Python 3.10+."""
from functools import cache
from math import gcd, prod
from pathlib import Path
from typing import NamedTuple

PRIMES = (2, 3, 5, 7, 11, 13, 17)
CERTIFICATE = (
    281999, 1204805, 7061938, 7556578, 7668804, 7958241, 18057715,
    19276807, 35274874, 37611942, 38582921, 39962778, 40209389, 42748156,
    44727082, 47829934, 55139807, 56611131, 63720527, 63745074, 65904012,
)


class Event(NamedTuple):
    i: int
    a: int
    x: int
    y: int
    r: int
    n: int

    def passes(self, u, v, M):
        # The denominator functional is (u,v) on numerator/denominator columns.
        den = (u*self.r + v*self.n) % M
        if gcd(den, M) != 1:
            return False
        h = -(u*self.x + v*self.y)*pow(den, -1, M) % M
        return self.a >= M+h


def read_events(path, M):
    lines = Path(path).read_text(encoding="ascii").splitlines()
    last = lines.pop().split()
    assert len(last) == 6 and last[0] == "end"
    length, *out = map(int, last[1:])
    rows = [[] for _ in range(4)]
    for line in lines:
        row, *data = map(int, line.split())
        e = Event(*data)
        assert 0 <= row < 4 and 2 <= e.i < out[row]-1 and e.a >= M
        assert not rows[row] or rows[row][-1].i < e.i
        assert all(0 <= value < M for value in e[2:])
        assert (e.x*e.n-e.y*e.r-(-1)**e.i) % M == 0
        rows[row].append(e)
    return length, out, rows


@cache
def necessary(primes):
    """Minimum size lower bound by successively covering largest classes."""
    if not primes:
        return 1
    best = 0
    for p in primes:
        m = necessary(tuple(q for q in primes if q != p))
        best = max(best, m+(m+p-1)//p)
    return best


def label(r, n, p):
    return r*pow(n, -1, p) % p if n % p else p


def masks(events, primes):
    """A bit is 1 when the event escapes this local kernel line."""
    result = []
    for p in primes:
        local = [(1 << len(events))-1]*(p+1)
        for j, e in enumerate(events):
            local[label(e.r, e.n, p)] ^= 1 << j
        result.append(local)
    return result


def survivors(local, bits, j=0):
    if j == len(local):
        yield bits
    else:
        for keep in local[j]:
            yield from survivors(local, bits & keep, j+1)


def check_certificate(events, primes):
    M = 2*prod(primes)
    assert all(e.a >= 2*M-1 for e in events)
    all_bits = (1 << len(events))-1
    essential = 0
    count = 0
    for bits in survivors(masks(events, primes), all_bits):
        assert bits, "an assignment covers all selected positions"
        if bits.bit_count() == 1:
            essential |= bits
        count += 1
    assert count == prod(p+1 for p in primes)
    assert essential == all_bits, "some selected position can be deleted"
    return count


def lift(choices, primes):
    """Both projective lifts mod 4, combined with the odd local lines."""
    M = 2*prod(primes)
    u, v = 0, 0
    for p, a in zip(primes[1:], choices[1:]):
        z = (M//p)*pow(M//p, -1, p)
        # A functional with kernel spanned by (a,1) or (1,0).
        if a == p:
            v += z
        else:
            u += z
            v -= a*z
    z = (M//4)*pow(M//4, -1, 4)
    for k in (0, 2):
        x, y = (k, 1) if choices[0] == 2 else (1, -choices[0]+k)
        yield (u+z*x) % M, (v+z*y) % M


def statistics(events, primes):
    """Exact minimum multiplicities and latest first successes over all frames."""
    M = 2*prod(primes)
    full = [e for e in events if e.a >= 2*M-1]
    partial = [e for e in events if e.a < 2*M-1]
    local = masks(full, primes)
    path = [0]*len(primes)
    minimum = len(events)+1
    min_full = len(full)+1
    last = last_full = 0
    absent = absent_full = 0
    witness = None

    def visit(j, bits):
        nonlocal minimum, min_full, last, last_full, absent, absent_full, witness
        if j < len(primes):
            for a, keep in enumerate(local[j]):
                path[j] = a
                visit(j+1, bits & keep)
            return
        count = bits.bit_count()
        min_full = min(min_full, count)
        if bits:
            first = full[(bits & -bits).bit_length()-1].i
            last_full = max(last_full, first)
            # Partial events can only add successes and move the first earlier.
            if first <= last and count >= minimum:
                return
        else:
            absent_full += 2
            first = None
        for u, v in lift(path, primes):
            n, pos = count, first
            for e in partial:
                if n >= minimum and pos is not None and pos <= last:
                    break
                if e.passes(u, v, M):
                    n += 1
                    if pos is None or e.i < pos:
                        pos = e.i
            minimum = min(minimum, n)
            if pos is None:
                absent += 1
            elif pos > last:
                last, witness = pos, (u, v)

    visit(0, (1 << len(full))-1)
    if witness:
        assert next(e.i for e in events if e.passes(*witness, M)) == last
    return min_full, last_full if not absent_full else None, minimum, last if not absent else None, witness


def main():
    print("z row events full actual min_full last_full min_exact last_exact witness")
    for primes in (PRIMES, PRIMES+(19,)):
        z = primes[-1]
        M = 2*prod(primes)
        length, out, rows = read_events(Path(__file__).with_name(f"cover-{z}.txt"), M)
        assert length == 1 << 26
        print("through", z, "digits including zero", *out, "necessary events", necessary(primes))
        for row, events in enumerate(rows):
            full = sum(e.a >= 2*M-1 for e in events)
            actual = sum(e.passes(0, 1, M) for e in events)
            if len(events) < necessary(primes):
                print(z, row, len(events), full, actual, "no universal cover by size")
            else:
                print(z, row, len(events), full, actual, *statistics(events, primes))
        if z == 17:
            chosen = [e for e in rows[2] if e.i in CERTIFICATE]
            assert tuple(e.i for e in chosen) == CERTIFICATE
            print("row 2 irredundant certificate", len(chosen),
                  "positions, assignments checked", check_certificate(chosen, primes))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    main()
