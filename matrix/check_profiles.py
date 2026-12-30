"""Deterministic checks. Python 3.10+ standard library. No data downloads."""
import math
from itertools import product
from fractions import Fraction as Q
from collections import defaultdict

def check(ok, label):
    if not ok:
        raise AssertionError(label)

def lse(*xs):
    m=max(xs)
    return m+math.log(sum(math.exp(x-m) for x in xs))

def log_A(a):
    return lse(4*a,math.log(4)-a)-math.log(5)

def log_B(a):
    return lse(math.log(2)+1.5*a,math.log(3)-a)-math.log(5)

def profile(a,theta):
    if theta is None:
        return log_A(a/2)
    return theta*log_A(a)+(1-theta)*log_B(a)

def limit(a,theta):
    return math.exp(max(0.,(profile(a,theta)-math.log(5))/a))

def threshold(theta):
    lo,hi=0.,4.
    for _ in range(60):
        m=(lo+hi)/2
        if profile(m,theta)>math.log(5):
            hi=m
        else:
            lo=m
    check(abs(profile(lo,theta)-math.log(5))<1e-12,'crossing')
    return lo

def line_trace(n,k,a,haar=False):
    # log of SUM of qth powers, q=a*n, on a full line, with k aligned peaks
    x=a*n*math.log1p(4/n)
    y=a*n*math.log1p(-1/n)
    if haar:
        return n*lse(x/2,math.log(4)+y/2)
    return k*lse(x,math.log(4)+y)+(n-k)*lse(math.log(2)+(x+y)/2,math.log(3)+y)

def finite(n,k,a,haar=False):
    # Diagonal comparison list. A circulant shift realizes k zeros on every line.
    # Dividing by R after adding identity copies. This is not the full kernel.
    blocks=(4 if haar else 2)*n
    logR=2*(n*math.log(5)+math.log1p(-math.exp(-n*math.log(5))))-math.log(4)
    mass=math.exp(math.log(blocks)+n*math.log(5)-logR)
    terms=lse(math.log1p(-mass),math.log(blocks)+line_trace(n,k,a,haar)-logR)
    return math.exp(terms/(a*n))

def enumerate_lines():
    for n in [2,3,4,5]:
        for k in range(n+1):
            for haar in [False,True]:
                val=[]
                for v in product(range(5),repeat=n):
                    f=math.prod((1+4/n if u==0 else 1-1/n) for u in v)
                    g=math.prod((1+4/n if u==int(i>=k) else 1-1/n)
                                for i,u in enumerate(v))
                    val.append((f if haar else f*g)**n)
                check(abs(math.log(sum(val))-line_trace(n,k,2,haar))<1e-10,
                      'full-line q=2n enumeration')
    print('Enumerated all line words n=2,...,5 for every k. PASS')

def exact_mixed(n,k):
    # DP for E[(sum U_i)^2(sum V_i)^2] with U,V = 5*hit - 1.
    d={(0,0):1}
    for i in range(n):
        new=defaultdict(int)
        for (x,y),m in d.items():
            for u in range(5):
                new[(x+5*(u==0)-1,y+5*(u==int(i>=k))-1)] += m
        d=new
    return Q(sum(x*x*y*y*m for (x,y),m in d.items()),5**n*n*n)

def formula(n,k):
    # Fourth cumulant correction at a shared peak and at separated peaks.
    cov=Q(5*k-n,n)
    return 16+2*cov**2+Q(4*k-11*(n-k),n*n)

if __name__=='__main__':
    enumerate_lines()
    for n in [5,10,25,50]:
        for k in [0,n//5,n]:
            check(exact_mixed(n,k)==formula(n,k),'mixed moment')
        print(f'Exact mixed trace, n={n}, k=n/5: {formula(n,n//5)}')
    check(threshold(.2) < 1.4 < threshold(None), 'separated thresholds')
    check(limit(1.4,.2) > 1 and limit(1.4,None) == 1, 'separated profiles')
    for label,theta in [('minimum',0),('typical',.2),('maximum',1),('Haar',None)]:
        edge=math.exp(2 if theta is None else (3+5*theta)/2)
        print(f'{label:8} threshold={threshold(theta):.9f} H(2)={limit(2,theta):.9f} edge={edge:.9f}')
        for n in [20,200,2000,20000]:
            k=0 if theta is None else round(theta*n)
            v=finite(n,k,2,theta is None)
            print(f'  diagonal list n={n:5} q=2n: {v:.9f}')
        check(abs(v-limit(2,theta))<.01,'finite list vs limit')
    print('PASS')
