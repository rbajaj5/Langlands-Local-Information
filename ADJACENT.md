# A one-sign test with adjacent denominators

We can keep only $D=M+1$ in the auxiliary family of [MEDIANT.md](MEDIANT.md). The main case uses two divisibility tests on consecutive denominators. A second case handles a reversal of their order. It occurs for the actual logarithm.

Use $M=4Q_n$ with $n\ge3$ and one of the four rows $(y,c)$ in [ULTRAFILTER §3](ULTRAFILTER.md). A return is an ordinary convergent $P/q$ of $y$ with $q>1$ and $P\equiv cq\pmod M$. Put

$$
D=M+1,\qquad z=\frac{y}{1+jMy},\qquad C=c+Mk,
\qquad \eta=\frac{C-z}{MD},\qquad 0\le j,k<D.
$$

**Theorem.** A return exists if and only if for some such $j,k$, a convergent of $\eta$ has denominator $N$ and preceding denominator $s$ with $0<s<N$, $M\mid N$, and one of the following conditions.

| Case | Additional tests |
|---|---|
| A | $D\mid s$ |
| B | $D\mid N+s$ and $Ms<N$ |

The cases are disjoint by coprimality. Both are tests of the observed pair. No future digit is needed. The remaining question is whether such pairs must occur at unbounded depths for $\log_3 2$.

## 1. Lift a return and its successor

Let $P'/q'$ be the immediate successor of $P/q$. For some $0<t<1$,

$$
y=\frac{Pt+P'}{qt+q'},\qquad |Pq'-P'q|=1.
$$

Indeed $t$ is the reciprocal of the next complete quotient after the successor. Choose $j$ so that $Q'=q'+jMP'$ is a unit modulo $D$. At every prime dividing $D$ there is at most one forbidden class since $M$ is a unit and $(P',q')$ is primitive. The Chinese remainder theorem supplies $j$. The shorter range $j<\min(D,4^{\omega(D)})$ also suffices by [MEDIANT §4](MEDIANT.md).

**A shorter search for these moduli.** In fact $0\le j\le t=\omega(D)$ suffices for either sign $D=M\pm1$, including the minus sign in [MEDIANT](MEDIANT.md). Every prime divisor of $D$ exceeds $n$, since every prime through $n$ divides $M$. Thus

$$
(n+1)^t\le D\le 4n^{n-2}+1<(n+1)^n
$$

for $n\ge3$. So $t<n$ and each prime excludes at most one of the $t+1$ consecutive choices. Without factoring $D$ we may replace $t$ by the largest integer $u$ with $(n+1)^u\le D$. This bounds the size of the search for a shear once a return is given. It does not imply a return.

Write $Q=q+jMP$. The shear preserves these two successive convergents. When $y<1$ it adds $jM$ to the first digit after zero. For $y>1$ and $j>0$ it prepends $0,jM$ to $[2;\ldots]$, since $1/z=jM+1/y$. In both cases the transformed columns are $(P,Q),(P',Q')$ and $Q<Q'$. The same parameter $t$ gives $z=(Pt+P')/(Qt+Q')$.

Choose the unique $k$ modulo $D$ such that $C Q'\equiv P'\pmod D$. Set

$$
R=\frac{CQ-P}{M},\quad L=DQ,\qquad
R'=\frac{CQ'-P'}D,\quad N=MQ'.
$$

Both numerators are integral, using $Q\equiv q\pmod M$ for the first. The determinant $RN-R'L=P'Q-PQ'$ has magnitude one. Substitution gives

$$
\eta=\frac{R\lambda+R'}{L\lambda+N},\qquad
\lambda=\frac{Mt}D\in(0,1).
$$

Equal denominators are impossible since $N\ge M>1$ and $\gcd(L,N)=1$.

* If $L<N$, the predecessor of $R'/N$ is $R/L$ with next complete quotient $1/\lambda>1$. Thus $s=L$ gives A.
* If $L>N$, subtract the current column once. Since $L/N<D/M=1+1/M$, the resulting denominator $s=L-N$ satisfies $0<s<N/M$. The predecessor is $(R-R')/s$ with next complete quotient $1+1/\lambda>1$. This gives B.

Here we use the elementary predecessor test of [ULTRAFILTER §3](ULTRAFILTER.md). A unimodular pair with smaller positive predecessor denominator and complete quotient greater than one realizes consecutive regular convergents. The reversal in B occurs in the lift to $\eta$, after the shear.

## 2. Pull back a successful pair

Let $R'/N$ and $R_0/s$ be the current and preceding convergents of $\eta$, with next complete quotient $A>1$. Put $b=0$ in case A and $b=1$ in case B. Define

$$
R=R_0+bR',\qquad L=s+bN,\qquad
Q=L/D,\quad Q'=N/M,\quad
P=CQ-MR,\quad P'=CQ'-DR'.
$$

These are integers. In A, $L<N$ and $D>M$ imply $Q<Q'$. In B, $M(s+N)<DN$ gives the same strict comparison. The two columns have determinant of magnitude one, and

$$
\eta=\frac{R+(A-b)R'}{L+(A-b)N},
\qquad z=\frac{P t+P'}{Q t+Q'},\qquad t=\frac D{M(A-b)}>0 .
$$

In B this uses the mediant and the current column. We need only positivity of $t$ here.

If $Q=1$, the last formula gives $|z-P|<1/Q'\le1/2$. This is impossible since $0<z<5/2$ for the listed slopes and $P\equiv3\pmod4$. Thus $Q>1$. Divide $Q'=aQ+u$ with $a\ge1$, $0<u<Q$ by coprimality. Then

$$
z=\frac{P(t+a)+(P'-aP)}{Q(t+a)+u}.
$$

The same predecessor test with $t+a>1$ proves that $P/Q$ is an ordinary convergent. We do not need $P'/Q'$ to be its immediate successor in this direction.

Finally $P\equiv cQ\pmod M$. Reversing the shear gives $q=Q-jMP$ and $P\equiv cq\pmod M$. As in [MEDIANT §3](MEDIANT.md), the initial possibilities with original denominator zero or one are excluded. Besides $0/1$ they are $1/(jM+1)$, $1/(jM)$ and $2/(2jM+1)$, all failing the congruence modulo 4. This proves the converse.

## 3. A restriction on the next digit if a depth is missed

There is also a one-way test that only uses a single denominator and the following digit. In any of these plus-sign transforms, let $R/L$ be a convergent with $D\mid L$ and $\gcd(L,M)=1$. **If the row has no return, the next digit must be 1.** Moreover $M$ cannot divide the next denominator, by case A.

Indeed set $Q=L/D$ and $P=CQ-MR$. Since $Q$ is coprime to $M$ and $R$ is coprime to $Q$, the pullback is reduced. If the next digit is $a\ge2$, then

$$
Q^2|z-P/Q|=\frac MD L^2|\eta-R/L|
<\frac M{Da}<\frac12.
$$

The same denominator-one exclusion applies. Legendre's criterion and reversal of the shear yield a return, a contradiction.

## 4. Checks for the logarithm

The [tests](test_adjacent.py) independently enclose $\eta$ by transforming two rational endpoints bracketing the actual $\theta$. These examples use the original index $i$ of $\theta$ and the auxiliary index $h$ of $R'/N$, counting the integer part at index zero.

| $M$ | Ray | $i$ | $j$ | $k$ | $h$ | Case | $\lfloor N/s\rfloor$ |
|---:|---|---:|---:|---:|---:|---|---:|
| 12 | $(5,3)$ | 20 | 0 | 8 | 28 | A | 14 |
| 12 | $(5,3)$ | 200 | 0 | 3 | 174 | B | 28 |
| 60 | $(5,3)$ | 260 | 1 | 4 | 246 | A | 3 |
| 60 | $(3,1)$ | 8017 | 0 | 14 | 8095 | B | 5921 |

The strict inequality in B matters. With $M=12$, $y=\theta/(2\theta-1)$, $j=0$ and $k=1$, the first two denominators of $(15-y)/156$ are $s=1,N=12$. Here $D\mid N+s$ but $Ms=N$ would give $Q=Q'=1$. The test correctly rejects this pair.

Run with Python 3.10 or later and assertions enabled.

~~~sh
python -m unittest -v test_adjacent
~~~
