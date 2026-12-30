# A return test allowing the missing primes to vary

We weaken the $(0,1)$ test in [RAYS.md](RAYS.md). We may omit 13 and 17 entirely, then miss additional large primes subject to a total weight bound. The ultrafilter converts sets of omissions that vary with the witness into one fixed exceptional set. This is a sufficient condition for oscillation under the same fixed prime-tail hypothesis as [PROJECTIVE §2](PROJECTIVE.md). Its infinite recurrence for $\theta=\log_3 2$ remains open.

## 1. A compactness step

Use $A=\{i:4\mid\ell_i+m_i\}$ and $N=2^{22}$. For a depth $n$ let $H_n$ consist of indices in $A$ satisfying both tests

$$
q\mid\ell_i\quad(3\le q\le\min(n,N),\ q\notin\{13,17\}),\qquad
\sum_{\substack{N<q\le n\\q\nmid\ell_i}}\frac1{\sqrt q-1}\le\frac1{256},
$$

where $q$ ranges over primes. One hit per depth, with no prescribed agreement about which large primes are missed, is equivalent to the following assertion.

**There exists a fixed set $S$ of primes above $N$ with $\sum_{q\in S}1/(\sqrt q-1)\le1/256$ such that at every depth there are arbitrarily late indices in $A$ with $q\mid\ell_i$ for every odd prime $q\le n$ outside $D=\{13,17\}\cup S$.**

Indeed, the $H_n$ decrease and no individual index survives forever. Its positive numerator has only finitely many prime divisors and the remaining weights have divergent sum by divergence of the prime reciprocal series. Thus nonemptiness at every depth implies each $H_n$ is infinite. Extend them and the cofinite sets to a free ultrafilter $\mathcal U$. Put

$$
S=\{q>N:\{i:q\nmid\ell_i\}\in\mathcal U\}.
$$

For each finite subset of $S$, intersect its miss sets with $H_n$ for $n$ at least as large as every prime in the subset. The intersection belongs to $\mathcal U$, so the finite sum of weights is at most $1/256$. Taking the supremum proves the bound for $S$. Outside $D$ the divisibility sets belong to $\mathcal U$ by the ultrafilter alternative and the small-prime condition. Their finite intersections with $A$ are infinite. The converse follows by charging all misses to $S$ above $N$.

## 2. The cost of these omissions

For a positive integer $k$ let $R(k)$ be the product of distinct odd primes dividing $k$ outside $D$. For $p>5$ set $d=(p-1)/R(p-1)$. A determining condition for the upper estimate on prime costs is

$$
2^d\equiv1\pmod p.
$$

In fact, at a fixed-set return through $n$, every prime $5<p\le n$ dividing $P_i$ satisfies this condition. In the cyclic quotient of order $R(p-1)$ the element $3^{\ell_i}2^{-m_i}$ maps to the identity because it has power-of-two order. The $3$ term vanishes there since $R(p-1)\mid\ell_i$, and $m_i$ is a unit modulo $R(p-1)$ by primitivity. Hence 2 maps to the identity. The sum test still excludes 5.

The [exact verifier](omitted_primes.py) computes the product over candidates $5<p<N$ to be greater than $0.8779$. On this range only the omissions 13 and 17 can matter. For candidates $p>N$, repeat [RAYS §3](RAYS.md) with $E=dR(d)$. Such primes are $1+tE$ and divide $2^d-1$, so at most $a=\lfloor d/22\rfloor$ are possible for each $d$. For even $d<N$ the same integral bound

$$
\min\left(\frac aN,\frac1{\max(E,N)}+\frac{\ln(1+aE/N)}E\right)
$$

sums to less than $0.0645$. Here again primes in $S$ cannot enter $R(d)$ for $d<N$.

For even $d\ge N$ the harmonic bound gives at most $(17/2048)/(\sqrt d\,R(d))$. The full series over even $d$ has the Euler product from RAYS, with each omitted prime $q$ changing its factor from $1+1/(q(\sqrt q-1))$ to $1+1/(\sqrt q-1)$. The ratio is

$$
1+\frac{q-1}{q(\sqrt q-1)+1}.
$$

The original upper bound $6.5$ times the ratios at 13 and 17 is less than $11.4$. The other ratios together cost at most $\exp(1/256)\le256/255$. The verifier sums the terms with $d<N$ downwards to more than $8.99$. Thus the candidate reciprocal sum above $N$ is at most

$$
T=0.0645+\frac{17}{2048}\left(11.4\frac{256}{255}-8.99\right).
$$

Under the fixed prime-tail hypothesis of PROJECTIVE §2 and $n>e^{10^7}$, divisors beyond $n$ have reciprocal sum below $0.00138$. Combining with the finite product gives

$$
\beta_i\ge0.8779(1-T-0.00138)=\frac{205357024813}{256000000000}>0.802 .
$$

Together with the unconditional liminf bound $1024/1285$ from [OSCILLATION §1](OSCILLATION.md), this proves oscillation **if** the stated tail input and nonemptiness at every depth hold. The arithmetic estimates alone do not give nonemptiness.

## 3. Finite checks

Run the following in the repository root with Python 3.10+ and assertions enabled.

~~~sh
python omitted_primes.py
~~~

The product multiplied by $10^9$ and rounded down is 877968806. The partial sum lower bound and finite tail upper bound in units of $10^{-14}$ are 899702470495018 and 6445978986970.

For the [certified prefix](ULTRAFILTER.md) of length $2^{24}$ the [scan](ultrafilter-results.txt) gives these counts with the mod-4 test included.

| Last prime required | 3 | 5 | 7 | 11 | 19 | 23 | 29 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Returns | 698459 | 116647 | 14473 | 1193 | 52 | 1 | 0 |

The unique witness through 23 is $i=9{,}972{,}653$. This depth is far too small to use the displayed lower bound on $\beta_i$.
