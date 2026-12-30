# Testing a return with two denominators

**The large next digit can be eliminated exactly.** For each of the four rows of [ULTRAFILTER §3](ULTRAFILTER.md) it suffices to check consecutive denominators in a finite family of auxiliary continued fractions. The number of auxiliary slopes per row is at most $M^{1+o(1)}$. They depend on the depth. I do not know how to force a successful pair at unbounded depths for $\theta=\log_3 2$.

[Checks on the actual digits](FORCING.md) · [2-adic obstruction to a direct Padé construction](PADE.md) · [Proof tests](test_mediant.py)

**Further reductions.** [ADJACENT](ADJACENT.md) needs only $D=M+1$ and at most $1+\omega(D)$ choices of shear. [CUSPS](CUSPS.md) gives four fixed slopes for all depths. [PREFIX](PREFIX.md) uses them to give a sufficient condition on the digits of the logarithm and a counterexample to ordinary prefix recurrence as a forcing argument. [SHIFTED_PADE](SHIFTED_PADE.md) separates the congruence conditions from the real approximation requirement.

## 1. Statement

Let $M=4Q_n$ where $Q_n$ is the product of the odd primes through $n\ge3$. Take $y,c$ from the given row. A return is a convergent $P/q$ of $y$ with $q>1$ and $P\equiv cq\bmod M$. In each row $c\equiv3\bmod4$.

Choose $e\in\{-1,1\}$, $D=M+e$ and integers $0\le j,k<D$. Put

$$
z=\frac{y}{1+jMy},\qquad C=c+Mk,\qquad \eta=\frac{C-z}{MD}.
$$

**Theorem.** A return exists if and only if for some such choice a convergent of $\eta$ has denominator $N$ and preceding denominator $s$ with

$$
\boxed{D\mid N,\qquad M\mid N+s,\qquad
\frac{N}{D}<\frac{N+s}{M}<\frac{2N}{D}.}
$$

Thus the data are the denominator and the denominator of the mediant with its predecessor. The strict inequalities are part of the test. In particular the middle integer cannot lie strictly between 1 and 2, so $N/D>1$ automatically. There is no condition on the next digit. The shift $k$ and shear $j$ allow us to keep the two adjacent columns primitive.

## 2. From a return to the denominator test

Let $P_0/u$ be the predecessor of $P/q$ and $B>1$ the next complete quotient, so $y=(PB+P_0)/(qB+u)$. Here $\delta=Pu-qP_0=\pm1$. In the actual four rows $Pq\ge6$ at a return. Indeed the possible fractions with $q>1$, $0<P<3q$ and $Pq<6$ are $1/2,1/3,1/4,1/5$ after reduction. Only $1/3$ satisfies $P\equiv3q\bmod4$, and none of the three slopes has $1/3$ as a convergent by their initial expansions in ULTRAFILTER §3.

Take $e=-1$ if $u/q\le1/2$, and $e=1$ otherwise. For any $j\ge0$ set

$$
Q=q+jMP,\qquad U=u+jMP_0,\qquad N=DQ,\qquad s=MU-eQ .
$$

The corresponding columns of $z$ are $(P,Q)$ and $(P_0,U)$. They have determinant $\delta$ and $0<U<Q$. The change in denominator ratio satisfies

$$
\left|\frac UQ-\frac uq\right|=\frac{jM}{qQ}\le\frac1{Pq}\le\frac16.
$$

For $e=-1$ this gives $U/Q\le2/3<1-2/M$. For $e=1$ it gives $U/Q>1/3>1/M$. In both cases $0<s<N$ and $N+s=M(Q+U)$, exactly the required inequalities.

Choose $j$ to make $U+Q=u+q+jM(P_0+P)$ a unit modulo $D$. The two sums $u+q,P_0+P$ are coprime by unimodularity and $M$ is a unit modulo $D$. At most one residue per prime is forbidden, so the Chinese remainder theorem applies. Now $s\equiv M(U+Q)\bmod D$ is also a unit. Define

$$
r=\frac{cQ-P}{M},\qquad
k\equiv(P_0+er-cU)s^{-1}\pmod D,\qquad R=r+kQ .
$$

The integer $r$ exists by the return condition. Then

$$
Rs+\delta=Q(cU-er-P_0+ks),\qquad R_0=\frac{Rs+\delta}{DQ}\in\mathbb Z .
$$

For $A=(MB+e)/D$ one obtains

$$
\eta=\frac{RA+R_0}{NA+s},\qquad Rs-NR_0=-\delta,\qquad A-1=\frac M D(B-1)>0.
$$

The two possible finite expansions of a reduced fraction with denominator greater than one give the two unimodular predecessors of smaller positive denominator. Hence $0<s<N$ and $A>1$ certify this pair of consecutive convergents. This is the same predecessor argument as in [ULTRAFILTER §3](ULTRAFILTER.md).

## 3. From the denominator test back to a return

Let $R/N,R_0/s$ be the current and preceding convergents and let $A>1$ be the next complete quotient. Set

$$
Q=N/D,\quad U=(N+s)/M-Q,\quad
P=CQ-MR,\quad P_0=CU-eR-DR_0,\quad B=(DA-e)/M .
$$

All four column entries are integers. We have $0<U<Q$, $PU-QP_0=NR_0-Rs=\pm1$ and $B-1=(D/M)(A-1)>0$. Substitution gives

$$
z=\frac{PB+P_0}{QB+U}.
$$

Thus $P/Q$ is a convergent of $z$ with $P\equiv cQ\bmod M$.

When $j=0$ this is the desired return. Otherwise $1/z=jM+1/y$. For $y<1$ the shear adds $jM$ to the first digit after zero. For $y>1$ it inserts $0,jM$ before the expansion $[2;t]$. Undoing it sends $(P,Q)$ to $(P,Q-jMP)$. The only initial possibilities with original denominator zero or one, apart from $0/1$, are

$$
1/(jM+1),\qquad 1/(jM),\qquad 2/(2jM+1).
$$

Each fails $P\equiv 3Q\bmod4$. The remaining columns deshear to convergents with $q>1$ and $P\equiv cq\bmod M$. This completes the equivalence.

## 4. How many shifts are needed?

Let $t=\omega(D)$ be the number of distinct prime factors. By inclusion-exclusion the number of permissible $j$ among $0,\ldots,H-1$ is at least

$$
H\prod_{p\mid D}(1-1/p)-(2^t-1)\ge H/2^t-(2^t-1).
$$

Each nonempty combination of forbidden classes has at most one unit of rounding error. Thus $j<\min(D,4^t)$ suffices, using CRT when $D\le4^t$. Since $t!\le D$, the factor $4^t$ is $D^{o(1)}$. The $D$ choices of $k$ give the stated count. This counts slopes, with no bound on how long they must be searched.

## 5. Actual certificates

For $M=19{,}399{,}380$ the [three original returns through 19](FORCING.md) all permit $j=0$.

| Original index | Target | $D$ | $k$ |
|---:|---|---:|---:|
| 8,468,215 | $(0,1)$ | 19,399,381 | 13,179,000 |
| 11,386,189 | $(3,5)$ | 19,399,379 | 13,448,258 |
| 20,961,731 | $(5,3)$ | 19,399,381 | 5,572,104 |

[The program](mediant.py) constructs these certificates from the original columns using residues modulo $M(M-1)(M+1)$. At these indices the current digit determines the sign since $u/q$ is the reversed continued fraction. These are forward constructions from known hits. In [independent small tests](test_mediant.py), rational intervals enclose both sides. The converse test enumerates every one of the $4(11^2+13^2)=1{,}160$ choices at $M=12$ through a common denominator cutoff and compares the recovered sets with the original columns.

The unresolved question is whether, for at least one row and arbitrarily large $M=4Q_n$, some member of this family has the displayed denominator pair. The change of variables does not give independence between the auxiliary continued fractions.
