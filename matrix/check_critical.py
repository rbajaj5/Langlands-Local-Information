"""Deterministic tests of Critical-Correlation.md. Python 3.10+, NumPy."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from itertools import product
from math import comb, exp, log1p, sqrt


def require(x, msg):
    if not x:
        raise AssertionError(msg)


def switch_counts(t):
    ans=[]
    for block in range(3):
        d=[1,0,0,0,0]
        for j in range(block*t,(block+1)*t):
            w=pow(4,j,5)*pow(3,3*t-1-j,5)%5
            d=[d[i]+d[(i-w)%5] for i in range(5)]
        ans.append(d)
    a=(2**t-1)//5
    require(ans==[[a+1,a,a,a,a]]*3, 'count recurrence')
    return np.array(ans[0],float)/float(2**t)


def support_test():
    # For each size (a,b) of R count every S meeting R by its row/column overlap.
    # Check that any distinct meeting pair involving a thick rectangle differs
    # somewhere outside the cross at a shared pivot.
    for n in (4,8,16,32):
        worst=0.
        e=1/n
        terms={a:[(u,w,comb(a,u)*comb(n-a,w))
                  for u in range(1,a+1) for w in range(n-a+1)]
               for a in range(1,n+1)}
        for a in range(1,n+1):
            for b in range(1,a+1):
                sm=0.
                for u,w,num in terms[a]:
                    for v,h,num2 in terms[b]:
                        d=a*b+(u+w)*(v+h)-2*u*v
                        k=(a-u+w)+(b-v+h)
                        if not d or min(a,b)==1 and min(u+w,v+h)==1:
                            continue
                        require(k>0 and d>=k+1, 'outside-cross difference')
                        sm+=num*num2*e**d
                worst=max(sm,worst)
        require(worst<=2*e*((1+2*e)**(2*n-1)-1)+1e-12, 'pivot count')
        print(f'n={n:2}: max thick interaction support sum={worst:.8f}')


def small():
    p=5
    x=np.array(list(product(range(p),repeat=4)))
    def det(m):
        return (m[...,0]*m[...,3]-m[...,1]*m[...,2])%p
    K=(det(x[:,None,:]-x[None,:,:])!=0).astype(float)
    delta=K.mean()
    rho0=1/(p**2-1)
    H=x[(det(x)==0)&(x!=0).any(1)]
    V=np.exp((2j*np.pi/p)*((x@H.T)%p))
    R1=V@V.conj().T
    require(np.linalg.norm(R1.imag,ord=np.inf)<1e-9,'real kernel')
    rem=K/delta-1+rho0*R1.real
    require(abs(np.linalg.norm(rem,2)/len(x)-rho0/(p-1))<1e-10,'rank-two tail')
    lines=[[0,1],[2,3],[0,2],[1,3]]
    def gram(mu):
        mean=mu@V
        W=np.sqrt(mu)[:,None]*(V-mean)
        G=W.conj().T@W
        disjoint=((H!=0).astype(int)@(H!=0).astype(int).T)==0
        require(np.max(abs(G[disjoint]))<1e-11,'centering')
        return W,G
    for t in (4,8):
        law=switch_counts(t)
        mu=law[x].prod(axis=1)
        W,G=gram(mu)
        for s in ([1,1,1,1],[0,1,2,3],[0,0,0,0]):
            nu=law[(-x-s)%p].prod(axis=1)
            Y,J=gram(nu)
            # The squared norm of the centered rank-one contribution is the
            # largest eigenvalue of the product of the centered Gram matrices.
            direct=np.linalg.norm((W@Y.conj().T).real,2)
            via_gram=np.linalg.eigvals(G@J).real.max()**.5
            require(abs(direct-via_gram)<1e-9,'Gram norm equality')
            joint=mu[:,None]*nu[None,:]*K
            joint/=joint.sum()
            a,b=joint.sum(1),joint.sum(0)
            normalized = joint / np.sqrt(a[:, None] * b)
            sv = np.linalg.svd(normalized, compute_uv=False)
            rho = sv[1]
            # Centering removes exactly the constant singular direction.
            centered = normalized - np.sqrt(a[:, None] * b)
            via_centering = np.linalg.svd(centered, compute_uv=False)
            require(abs(sv[0]-1) < 1e-10 and
                    np.max(abs(sv[1:]-via_centering[:-1])) < 1e-10,
                    'entire nonconstant spectrum')
            require(len(H) == (p**2-1)**2 // (p-1), 'rank-one count')
            best=0.
            witness=0.
            for line in lines:
                for v in product(range(p),repeat=2):
                    ix=(x[:,line]==v).all(axis=1)
                    best=max(best,p**2*sqrt(mu[ix].sum()*nu[ix].sum()))
                    aa,bb=a[ix].sum(),b[ix].sum()
                    witness=max(witness,sqrt(aa*bb/((1-aa)*(1-bb))))
            k=max(sum(s[j]==0 for j in line) for line in lines)
            z=2.**(-t)
            M=(1+4*z)**k*((1+4*z)*(1-z))**((2-k)/2)
            require(abs(M-best)<1e-10 and witness<=rho+1e-10,'line extremum')
            print(f't={t} s={s}: M={M:.7f}  centered rank-one norm={direct:.7f}  '
                  f'row/column lower ratio={witness/rho0:.7f}  actual ratio={rho/rho0:.7f}')


def critical():
    print('Critical n=2^t. Values below are line factors M, not finite HGR values.')
    for t in (4,8,12,16,32,64):
        switch_counts(t)
        n=2**t
        z=1/n
        out=[]
        for k in (0,n//5,n):
            logM=((n+k)*log1p(4*z)+(n-k)*log1p(-z))/2
            require(abs(logM-(3+5*k/n)/2)<=17/n,'asymptotic expansion')
            out.append(f'{exp(logM):.9f}')
        print(f't={t:2}: k=0, floor(n/5), n: '+', '.join(out))


if __name__=='__main__':
    support_test()
    small()
    critical()
    print('PASS')
