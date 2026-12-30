"""Upper bounds on D_(2^n) in units of 10^-16, using integer arithmetic."""

from math import isqrt, prod

S = 10**16
N = 512
PRIMES = [p for p in range(3, 1000, 2)
          if all(p % d for d in range(3, isqrt(p)+1, 2))]


def up(a, b):
    return (a+b-1)//b


def row(n):
    # M_n, the upper bound on all c_p in this interval.
    mass = up(S*(10*n+17), 10*n*n)
    J = 4*n//3
    total = up(2*mass, J)
    unit = 1 << n
    # Progression costs for each choice of k. A fixed wheel always works.
    # Use more small primes as the interval gets longer.
    wheel = [0]
    for k in range(1, n):
        w = min(len(PRIMES), max(0, n-k-8))
        num = prod(p-1 for p in PRIMES[:w])
        den = prod(PRIMES[:w])
        wheel.append(up(S*(num*(1 << (n-k)) + den*(1 << w)), den*unit))
    for j in range(3, J):
        s = isqrt(isqrt(1 << (j+1)))
        u = s//2
        C = 17*(s*(s+1)*(2*s+1) - 2*u*(u+1)*(2*u+1))
        B = 30*n*unit
        # A few nearby k suffice for the bound. No optimality is needed.
        k = max(1, min(n-1, (B.bit_length()-C.bit_length()-n.bit_length()+3)//2))
        cost = mass
        for t in range(max(1, k-1), min(n, k+3)):
            cost = min(cost, wheel[t] + up(S*(C << t), B))
        total += up(2*cost, j*(j+1))
    return up(1000*total, 693)


def main():
    # Baseline at h >= 2^(3n/5), plus a geometric small-order tail.
    assert 97**20 * 2 > 100**20
    tail = up(S*5000*(10*(N-1)+17), 3*693*10*(N-1)**2) + up(S*100, 3*2**25)
    for n in range(N-1, 25, -1):
        tail += row(n)
        if n <= 32:
            print(f"D_(2^{n}) <= {tail}/{S}")
    assert tail < S*1081//10000


if __name__ == "__main__":
    main()
