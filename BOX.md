# Simultaneous returns with a relaxed approximation bound

## What changes

Let $\theta=\log_3 2$, or any irrational in $(0,1)$. Write $v_i=(\ell_i,m_i)$ for its ordinary convergent columns. A slightly larger family of reduced fractions admits a strong finite-intersection theorem with **prescribed** arithmetic data. The proof uses both columns of an actual adjacent frame. The new fractions need not be ordinary convergents.

For a positive integer pair $z=(a,b)$ and a power of two $k\ge1$, put

$$
P_k(z)=\frac{3^{ka}-2^{kb}}{3^a-2^b},\qquad
\beta_k(z)=\frac{\varphi(P_k(z))}{P_k(z)},\qquad X_k(z)=-\ln\beta_k(z).
$$

**Theorem.** Fix any primitive positive integer pair $w$ and any real function $f(q)\to+\infty$ on the positive integers. There are primitive positive pairs $z_n=(a_n,b_n)$ indexed by $n\ge5$, with $b_n$ strictly increasing, such that

$$
b_n^2|\theta-a_n/b_n|\le(\ln\ln b_n)f(b_n),\qquad
z_n\equiv w\pmod{n!},\qquad
\sup_{j\ge0}|X_{2^j}(z_n)-X_{2^j}(w)|\longrightarrow0.
$$

In particular one can take the upper bound $(\ln\ln b_n)^{1+\varepsilon}$ for any $\varepsilon>0$. No uniform prime-tail hypothesis is needed.

For $w=(3,1)$, the mod-4 condition and every fixed finite set of odd-prime tests of [RAYS.md](RAYS.md) hold eventually. On this enlarged set of approximants their intersections are infinite. Pushing any free ultrafilter on $n$ forward by $n\mapsto z_n$ gives a single free ultrafilter containing them all.

The target $(3,1)$ misses 5, and every other prime divisor is a candidate in RAYS §3, since its order is a power of two. Thus for every power of two $k$,

$$
\beta_k(3,1)\ge0.887685955(1-0.074)>0.8219.
$$

The other target $(1,1)$ gives $3/2$, which has order 4 modulo 5, so $\beta_k(1,1)\le0.8$ whenever $4\mid k$. The two constructions give separated subsequences even when the powers vary arbitrarily subject to $k\ge4$.

## Summability by largest odd prime

For each prime $p\ge5$ let $d_p=2^j h_p$ be the order of $\langle 2,3\rangle$ modulo $p$, with $h_p$ odd. Write $c_p=\ln(p/(p-1))$ and let $r_p$ be the largest prime factor of $h_p$, with $r_p=1$ if $h_p=1$. Set $C_r=\sum_{r_p=r}c_p$. Then

$$
C_1<\infty,\qquad \sum_{r>1} C_r/r<\infty. \tag{1}
$$

Indeed all primes with fixed $d_p=d$ divide $2^d-1$ and are distinct integers $1+ud$. There are at most $d$ of them, so their total cost is at most $(1+\ln d)/d$ by $c_p\le1/(p-1)$. Summing over $d=2^jh$ gives at most $2(1+\ln2+\ln h)/h$.

For $r>1$, write $h=rm$ with all prime factors of $m$ at most $r$. Summing the last bound by geometric series gives

$$
C_r\le\frac{2}{r}\prod_{t\le r}(1-1/t)^{-1}
\left(1+\ln 2+\ln r+\sum_{t\le r}\frac{\ln t}{t-1}\right)
\ll\frac{\ln^3(2r)}r,
$$

where $t$ ranges over primes. Here we use the Mertens product estimate in [OSCILLATION §2](OSCILLATION.md) and bound the last sum by including all integers from 2. This proves (1).

Call $p$ a hit at $(a,b)$ if $3^a2^{-b}$ has nonidentity power-of-two order modulo $p$. By the geometric sum, divisibility by $p$ at a given $k$ is equivalent to a hit of order dividing $k$. Neither 2 nor 3 divides $P_k$. At the fixed $w=(u,v)$ all hits have finite total cost. Indeed for exact order $d=2^j$ the primes divide $|3^{ud}-2^{vd}|<2^{Ad}$ for some fixed positive integer $A$. Their total cost is at most $(1+\ln(Ad))/d$ by the same harmonic bound.

## A box in an adjacent frame

Fix $n\ge5$. By (1) all primes with $r_p\le n$ have finite total cost. Choose finitely many of them so that the excluded ones with $r_p\le n$ cost below $1/n$. Let $M$ be the least common multiple of $n!$ and the $d_p$ of the chosen primes. Every prime factor of $M$ is at most $n$. Congruence to $w$ modulo $M$ makes the divisibility tests identical for every chosen prime and every $k$.

At an arbitrarily late frame $x=v_{i-1},y=v_i$ write $w\equiv A_0x+B_0y\bmod M$ with $1\le A_0,B_0\le M$. Unimodularity gives $\gcd(A_0,B_0,M)=1$. Take

$$
z=A x+B y,\quad A=A_0+Ms,\quad B=B_0+Mt,\qquad 1\le s,t\le L .
$$

Keep only $\gcd(A,B)=1$, equivalent to primitivity of $z$. At least $L^2/4$ pairs remain for large $L$ at fixed $M$. No prime dividing $M$ divides both coefficients. Each other prime $r\le L$ excludes at most $(L/r+1)^2$ pairs, costing at most $(\zeta(2)-1)L^2+O(L\ln L)$ in all. Larger primes exclude at most one pair each and only those up to $(L+1)M$ matter.

For $z=(a,b)$ we have $m_i\le b\le Z=2(L+1)M m_i$. Each of $x,y$ has absolute linear approximation error at most $1/m_i$, so

$$
b^2|\theta-a/b|\le 4(L+1)^2 M^2.
$$

Put $U=\ln\ln m_i$, $V=\min(U,\inf_{q\ge m_i} f(q))$, and $L=\lceil\sqrt{U\sqrt V}\rceil$ for large $i$. Then $V\to\infty$, $L^2/U\to\infty$ and $L=O(U^{3/4})$. At fixed $M$ the last displayed bound is eventually at most $UV\le(\ln\ln b)f(b)$.

## The average cost beyond depth n

If $r=r_p>n$, then $r\nmid M$. Hits lie on one line through zero modulo $r$ in the $(A,B)$ coordinates. Indeed the map $(a,b)\mapsto 3^a2^{-b}$ followed by the cyclic quotient of order $r$ is surjective, and the frame is invertible modulo $r$. Its kernel is a line containing all hits. This gives two bounds on the number of retained hits per prime.

* Fixing one of $s,t$ leaves at most one residue class of the other modulo $r$, choosing the variable with nonzero coefficient. The count is at most $L^2/r+L$.
* Two different primitive positive pairs $(A,B)$ in the box have nonzero determinant. For two hits it is divisible by $r$ and also by $M$, since their residues modulo $M$ coincide. Their angular separation is at least $r/(2M(L+1)^2)$ by the determinant formula and $\sin t\le t$ for $t\ge0$. The first quadrant therefore holds at most $1+\pi M(L+1)^2/r$ such pairs.

Write $E(t)=\sum_{r>t} C_r/r$. For a fixed $T>n$ use the first count for $n<r\le T$ and the second for $r>T$. First restrict to $p\le Z^4$. The constant 1 in the second count costs $O(\ln\ln Z)$ in total by the Mertens product bound. All primes above $Z^4$ cost at most $3/Z$ per pair by [OSCILLATION §2](OSCILLATION.md), whose last estimate uses only $1\le a,b\le Z$. Dividing by the number retained bounds the mean cost of hits with $r_p>n$ by an absolute constant times

$$
E(n)+\frac{\sum_{n<r\le T} C_r}{L}
+M E(T)+\frac{\ln\ln Z}{L^2}+\frac1Z.
$$

Choose $T$ after $M$ so that $M E(T)<1/n$. Now take $i$ large enough that $m_i$ exceeds the previous denominator and the second, fourth and fifth terms are each below $1/n$. This is possible since $\ln\ln Z=O(U)$ at fixed parameters. Choose a retained pair with cost no larger than the mean. As $n\to\infty$, its cost from $r_p>n$ tends to zero by (1). The corresponding cost at $w$ also tends to zero by the fixed-target estimate. The remaining discrepancies cost at most $1/n$ because all chosen primes agree. This proves the uniform conclusion.

## Boundary of the result

The two free coefficients give enough points to average the cost of exceptional primes. Restricting to ordinary convergents removes this choice. In fact the constructed pairs use strictly positive coefficients of two consecutive columns and lie strictly between their fractions, with denominators larger than both. Such fractions can include later convergents but this construction does not certify that any selected pair is one. Strong finite intersection on the original index set remains unresolved.
