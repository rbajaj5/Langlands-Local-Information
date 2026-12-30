# A squarefree recurrence test for the totient ratio

One convergent at a time suffices. The four directions below need only match modulo distinct odd primes. No higher odd prime powers, prescribed blocks of digits, or lower bound on the frequency of visits are required. The infinite recurrence for $\log_3 2$ remains open here.

The [ultrafilter analysis](ULTRAFILTER.md) gives an equivalent partial quotient test and extends the finite search to 16,777,216 columns. See also the [criterion allowing omissions](OMISSIONS.md).

## 1. Statement

Use the ordinary convergent columns $v_i=(\ell_i,m_i)$ of an irrational slope in $(0,1)$, with $v_0=(0,1)$ and $i\ge1$. For arbitrary powers of two $b_i\ge256$, put

$$
P_i=\frac{3^{b_i\ell_i}-2^{b_i m_i}}{3^{\ell_i}-2^{m_i}},
\qquad \beta_i=\frac{\varphi(P_i)}{P_i}.
$$

Let $Q_n$ be the product of the odd primes through $n$ and set

$$
\mathcal R=\{(0,1),(3,1),(5,3),(3,5)\}.
$$

A return at depth $n$ means that one column satisfies

$$
\ell_i+m_i\equiv0\pmod4,\qquad
v\ell_i-u m_i\equiv0\pmod{Q_n}
\quad\text{for some }(u,v)\in\mathcal R .
$$

Use one common direction across all the primes for that column. It can change from one return to the next.

**Conditional result.** Suppose there are returns with $i,n\to\infty$. Suppose also that the reciprocal sum over primes $p>n$ dividing $P_i$ tends to zero along those returns. Then

$$
\liminf_i\beta_i\le\frac{1024}{1285}<0.8<
0.801916\le\limsup_i\beta_i.
$$

For the direction $(0,1)$ alone, the same proof gives $0.920\cdot0.926=0.85192$ as the lower bound for the limsup.

The tail assumption follows from the qualitative uniform reciprocal tail discussed in [TOTIENT.md](TOTIENT.md), subject to its analytic inputs. Even the single fixed cutoff hypothesis in [PROJECTIVE.md §2](PROJECTIVE.md) suffices for a limsup above $0.8$. The argument below separates this input from the elementary estimate for the four directions.

## 2. Which primes can occur?

By the geometric sum, neither 2 nor 3 divides $P_i$. For $p\ge5$ a divisor requires $g_i=3^{\ell_i}2^{-m_i}$ to have nonidentity power-of-two order modulo $p$. At 5 we have $3\equiv2^{-1}$, so the mod-4 condition makes $g_i=1$ and excludes 5.

Write $r(k)$ for the product of the distinct odd primes dividing $k$. For each prime $p>5$, put

$$
d(p)=\frac{p-1}{r(p-1)} .
$$

For a direction $(u,v)$ call $p$ a candidate if

$$
3^{u d(p)}\equiv 2^{v d(p)}\pmod p.
$$

This permits order one and allows the odd factors left in $d(p)$. For example, $9\mid p-1$ leaves at least one factor of 3 in $d(p)$.

**Claim.** At a return every prime divisor $5<p\le n$ is a candidate for the chosen direction.

Indeed $R=r(p-1)$ divides $Q_n$. For each prime $q\mid R$ the zero determinant makes the two vectors proportional over $\mathbb F_q$. Both are primitive, so the multiplier is nonzero. Combining by the Chinese remainder theorem gives $(\ell_i,m_i)\equiv w(u,v)\bmod R$ for a unit $w$. In the quotient of $\mathbb F_p^\times$ by the subgroup of order $d(p)$, a cyclic group of order $R$, the image of $g_i$ is trivial since $R$ is odd. That image is the $w$-th power of the image of $3^u2^{-v}$. Raising to $w$ is an automorphism. Thus $3^u2^{-v}$ belongs to the subgroup of order $d(p)$, as claimed. If $R=1$ this is automatic.

## 3. An elementary bound for all candidates

Let $N=2^{22}$. The [verifier](rays.py) multiplies $1-1/p$ exactly for candidates $5<p<N$. The values below are rounded down.

| Direction | Product through $N$ |
|---|---:|
| $(0,1)$ | 0.920020927 |
| $(3,1)$ | 0.887685955 |
| $(5,3)$ | 0.884730475 |
| $(3,5)$ | 0.866986193 |

**Tail claim.** For any one of these directions the sum of $1/p$ over its candidates $p>N$ is below $0.074$.

Group the primes by the even integer $d=d(p)$. Set $E=d\,r(d)$ and $a=\lfloor8d/22\rfloor$. Since $r(d)\mid r(p-1)$, every such $p$ has the form $1+tE$ for a distinct positive integer $t$. They divide the nonzero integer $|3^{ud}-2^{vd}|<2^{8d}$, so at most $a$ exceed $N$.

For $d<N$ their reciprocal sum is at most

$$
\min\left(\frac aN,\;
\frac1{\max(E,N)}+\frac{\ln(1+aE/N)}{E}\right).
$$

Indeed the first prime costs at most $1/\max(E,N)$, and the following reciprocals are bounded by the integral of $1/(N+xE)$ from 0 to $a$. The verifier sums these bounds to less than $0.063$. It uses $\ln 2<0.694$ and the bit length of $\lfloor1+aE/N\rfloor$ for an upper bound on the base-2 logarithm. It rounds up in units of $10^{-14}$.

For $d\ge N$ the harmonic sum gives $(1+\ln d)/E$ since $a\le d$. As $(1+\ln d)/\sqrt d$ is decreasing here, this is at most

$$
\frac{17}{2048}\cdot\frac{1}{\sqrt d\,r(d)}.
$$

The full series has a convenient product

$$
C=\sum_{d\ \mathrm{even},\ d\ge2}\frac1{\sqrt d\,r(d)}
=(1+\sqrt2)\prod_{q\ \mathrm{odd\ prime}}
\left(1+\frac1{q(\sqrt q-1)}\right)<6.5 .
$$

For the bound, the log of the omitted product after 47 is at most

$$
\frac76\sum_{k\ge49,\ k\ \mathrm{odd}}k^{-3/2}
\le\frac7{6\sqrt{47}}<\frac7{40}.
$$

Use the integral from 47 with step two. Bound the omitted product by $1/(1-7/40)$ and use integer square roots on the finite product. The verifier also sums the terms with $d<N$ downwards to obtain more than $5.3$. Hence the remaining charge is below $(17/2048)(6.5-5.3)<0.011$, proving the claim.

## 4. From a return to a high value

Put $\tau_{i,n}=\sum_{p\mid P_i,\ p>n}1/p$. For $n\ge N$ the candidate argument and $\prod(1-x_j)\ge1-\sum x_j$ for $0\le x_j\le1$ give, when the bracket is positive,

$$
\beta_i\ge 0.866\left(1-0.074-\tau_{i,n}\right).
$$

This yields $0.866\cdot0.926=0.801916$ in the limit under the qualitative assumption. Under the fixed cutoff alternative, eventually $n>e^{10^7}$ and $\tau_{i,n}\le0.00138$, giving a bound above $0.8$. The unconditional low bound comes from [OSCILLATION.md §1](OSCILLATION.md). In every adjacent pair at least one column hits 5, and that column also hits at least one of 17 and 257.

## 5. Finite checks for $\log_3 2$

The [exact output](rays-results.txt) uses columns 1 through 65,536. Each column counts once in the union even where directions coincide.

| $Q_n$ | $1$ | $3$ | $15$ | $105$ | $1155$ | $15015$ | $255255$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Returns | 10976 | 5500 | 1850 | 251 | 25 | 3 | 0 |

At $15015$ the matches are column 10844 with direction $(3,1)$ and columns 22653 and 33891 with direction $(5,3)$. These depths do not by themselves bound the actual reciprocal tails. The table certifies neither a high value at these indices nor returns at arbitrarily large depths.

Run from the repository root with Python 3.10 or later and assertions enabled.

~~~sh
python rays.py | diff -u rays-results.txt -
~~~

## 6. Why a finite prefix cannot decide this condition

After any fixed prefix, take the current adjacent columns $x,y$ and $M=4Q_n$. They form a basis modulo $M$. Write $(3,1)=Ax+By$ in that basis. Choose a positive next digit $a$ such that $B-aA$ is a unit modulo $M$. This is possible by the Chinese remainder theorem since at each prime at most one residue is forbidden and $A,B$ cannot vanish together. Choose a second digit $b\equiv A/(B-aA)\pmod M$. The resulting column satisfies

$$
y+b(x+ay)\equiv (B-aA)^{-1}(3,1)\pmod M .
$$

This gives the desired return, including the condition modulo 4. Both digits may be taken as large as desired. Iterating at increasing depths gives an extension with a strictly increasing tail of digits that makes every required return. In particular no fixed nonempty word recurs infinitely often in that example.

Conversely, after any prefix one can arrange that both adjacent column sums are nonzero modulo 4. If the current column sum is nonzero, append a multiple of 4 when the other sum is nonzero, and append 1 otherwise. If the current sum vanishes, the preceding one is nonzero by unimodularity. First append 1 to move that nonzero sum to the current position and then use the preceding rule. Now append only multiples of 4, so the two sums just alternate. There are no further returns. This constructs two different extensions of the same prefix for the congruence test. Failure of the test alone says nothing about convergence of the totient ratio.
