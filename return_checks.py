"""Integer certificates for RETURN.md. Python 3.10+, no third-party modules."""

import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from pathlib import Path
from subprocess import check_output

from order_tail import K, SCALE as S, odd_sieve
from oscillation import convergents
from projective_windows import (check_targets, cost, directions, exp_lower,
                                height_bits, small_total, small_weights)

N, WIDTH = 65536, 512
MILLI = S // 1000
# Log threshold for the low value, its upper bound, log threshold for
# the high value, its lower bound. All four fields in units of 10^-4.
LEVELS = {512: (5300, 5890, 4959, 6090), 1024: (5448, 5800, 4790, 6190),
          2048: (5650, 5690, 4710, 6240), N: (6118, 5430, 4600, 6310)}


def small(exe, digits):
    """Check the C scan against the prime list and direct modular powers."""
    sieve = odd_sieve(K)
    primes = [p for p in range(5, K, 2) if not sieve[p//2]]
    n = len(digits)-1
    data = ' '.join(map(str, [n, *digits[1:]])) + '\n'
    lines = check_output([exe], input=data, text=True).splitlines()
    assert len(lines) == len(primes) == 6540
    # Independent check at every prime on a short prefix, plus later columns.
    samples = {}
    x, y = (1, 0), (0, 1)
    for i, d in enumerate(digits[1:], 1):
        x, y = y, (x[0]+d*y[0], x[1]+d*y[1])
        if i <= 16 or i in (512, 1024, 48176, n):
            samples[i] = y
    low, upper = [0]*(n+1), [0]*(n+1)
    for expected, line in zip(primes, lines):
        p, *hits = map(int, line.split())
        assert p == expected
        lo = int(sum(F(S, j*p**j) for j in range(1, 7)))
        hi = cost(p)
        last = 0
        actual = {}
        for z in hits:
            i = abs(z)
            assert last < i <= n
            last = i
            if i in samples:
                actual[i] = z
            upper[i] += hi
            if z > 0:
                low[i] += lo
        for i, (ell, m) in samples.items():
            g = pow(3, ell % (p-1), p) * pow(2, (-m) % (p-1), p) % p
            sign = 0
            if g != 1 and pow(g, (p-1) & (1-p), p) == 1:
                sign = 1 if pow(g, 256, p) == 1 else -1
            assert actual.get(i, 0) == sign*i
    return low, upper


def medium(exe, digits):
    """Split into 512-column pieces, including the two initial columns."""
    words = [digits[r+2:r+WIDTH] for r in range(1, N+1, WIDTH)]
    totals = []
    for i in range(0, len(words), 16):
        batch = words[i:i+16]
        lines = [str(len(batch))] + [' '.join(map(str, [len(w), *w])) for w in batch]
        raw = check_output([exe], input='\n'.join(lines)+'\n', text=True)
        p, w, *values = map(int, raw.split())
        assert (p, w) == (3951267, 422453314457)
        assert len(values) == len(batch) and all(m >= w for m in values)
        totals.extend(values)
    return totals


def coefficients(word):
    """Frame-independent small-prime cost for a 1024-column word."""
    if not hasattr(coefficients, 'weights'):
        coefficients.weights = small_weights()
    return len(set(directions(60, word))), small_total(word, coefficients.weights)


def fee(h, n, med):
    # 0.1081 * 0.694 * h + 0.0009 * n, in units of 1/S, plus medium.
    return med + 1081*694*h*(S//10**7) + 9*n*(S//10000)


def constants(bits):
    assert 65 <= bits == 112202
    assert F(8*694*bits, 31000) < exp_lower(10, 40)
    assert 3*N*S < 2**64   # the entire residual costs less than one unit
    assert F(2*10**7, 31) < exp_lower(F(134, 10), 40)
    j = 2**28
    assert F(2*694*j, 31000) < exp_lower(F(164, 10), 50)
    assert F(164, 10)+F(4*100000*WIDTH, j) < F(172, 10)
    assert F(134, 10)+F(138*WIDTH, 100000) < F(172, 10)
    assert exp_lower(-F(51, 100)) > F(60, 100)
    assert exp_lower(-F(504, 1000)) > F(60, 100)
    for x, b, t, a in LEVELS.values():
        assert exp_lower(F(x, 10000), 12)*b > 10000
        assert exp_lower(-F(t, 10000))*10000 > a


def check_blocks(digits, sizes, low, upper, med):
    print('Units per nat', S, 'final denominator bits', sizes[-1])
    print('width blocks min_peak min_surplus low_count high_count min_high_per_block')
    for n, (x, b, t, a) in LEVELS.items():
        threshold = t*(S//10000)
        peaks, surpluses, counts = [], [], []
        for r in range(1, N+1, n):
            s = r+n-1
            assert sizes[s] >= 65
            i = (r-1)//WIDTH
            h = height_bits(digits[r+2:s+1])
            base = fee(h, n, sum(med[i:i+n//WIDTH]))
            peaks.append(max(low[r:s+1]))
            deficits = [max(threshold-u, 0) for u in upper[r:s+1]]
            extra = sum(deficits) - base - 10*S - 1
            assert extra > 0 and peaks[-1] >= x*(S//10000)
            counts.append(extra//threshold+1)
            if n == WIDTH:
                score = sum(max(510*MILLI-u, 0) for u in upper[r:s+1]) - base
                assert score > 17200*MILLI
                surpluses.append(score)
            else:
                surpluses.append(extra)
        lows = sum(v >= x*(S//10000) for v in low[1:])
        print(n, len(peaks), min(peaks), min(surpluses), lows, sum(counts), min(counts))
    print('Peak column', low.index(max(low)), 'lower log cost', max(low))
    assert low.index(max(low)) == 48176
    print('Medium totals by consecutive 512-column block')
    for i in range(0, len(med), 8):
        print(i+1, *med[i:i+8])


def check_words(digits, med, jobs):
    starts = list(range(1, N+1, 1024))
    words = [digits[r+2:r+1024] for r in starts]
    skipped = []
    largest = 0
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for j, (count, value) in enumerate(pool.map(coefficients, words)):
            if count < 144:
                skipped.append((starts[j], count))
            n = 1024
            total = value + fee(height_bits(words[j]), n, sum(med[2*j:2*j+2]))
            total += 13400*MILLI + n*138*(S//100000)
            assert total < 504*MILLI*n
            largest = max(total, largest)
    assert skipped == [(11265, 143), (33793, 143), (34817, 143)]
    print('Word test passed', len(words)-len(skipped), 'of', len(words))
    print('Largest word bound numerator', largest, 'denominator', 1024*S)
    print('Incomplete coverage (first column, directions)', skipped)


def main():
    if not __debug__ or len(sys.argv) not in (3, 4):
        raise SystemExit('Use python return_checks.py ./return_scan ./window_weights [jobs]')
    scanner, engine = [str(Path(s).resolve()) for s in sys.argv[1:3]]
    jobs = int(sys.argv[3]) if len(sys.argv) == 4 else 1
    digits, sizes = convergents(N)
    check_targets()
    constants(sizes[-1])
    low, upper = small(scanner, digits)
    med = medium(engine, digits)
    check_blocks(digits, sizes, low, upper, med)
    check_words(digits, med, jobs)


if __name__ == '__main__':
    main()
