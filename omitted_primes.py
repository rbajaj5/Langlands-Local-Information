"""Bounds for the relaxed criterion in OMISSIONS.md."""
from fractions import Fraction as F
from math import gcd, isqrt
from rays import radical_table, odd_sieve, SCALE, N


def omitted():
    sieve = odd_sieve(N)
    rad = radical_table()
    for k in range(1, N//2):
        rad[k] //= gcd(13*17,rad[k])
    product = F(1)
    for p in range(7, N, 2):
        if not sieve[p//2] and pow(2,(p-1)//rad[p//2],p)==1:
            product *= F(p-1,p)
    partial = units = 0
    for k in range(1,N//2):
        d, r = 2*k,rad[k]
        E,a = d*r,d//22
        partial += isqrt(SCALE**2 // d)//r
        bits = (1+a*E//N).bit_length()
        units += 2+min(SCALE*a//N,SCALE//max(E,N)+SCALE*694*bits//(1000*E))
    # Increase C at the two omitted primes by the ratios of Euler factors.
    C = F(13,2)
    for q in (13,17):
        C *= 1+F((q-1)*1000,q*(isqrt(10**6*q)-1000)+1000)
    assert C < F(114,10)
    print('C cap, floor(product*1e9), partial, units, scale',
          C, int(product*10**9), partial, units, SCALE)
    assert product > F(8779,10000)
    assert F(partial,SCALE) > F(899,100)
    assert F(units,SCALE) < F(645,10000)
    # An extra set above N with total weight <= 1/256 costs at most 256/255.
    tail = F(645, 10000) + F(17, 2048)*(F(114, 10)*F(256, 255)-F(899, 100))
    lower = F(8779, 10000)*(1-tail-F(138, 100000))
    print('lower allowing fixed tail',lower,float(lower))
    assert lower > F(802,1000)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Please enable assertions.')
    omitted()
