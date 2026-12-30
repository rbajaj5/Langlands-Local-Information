# One changed digit and the return problem for log₃ 2

**Follow-up.** [LOG_RETURN](LOG_RETURN.md) gives a restriction on overlaps specific to the logarithm, an arithmetic equivalence and a scan of $2^{26}$ digits. The [one-digit construction](MARKER.md) separates exact recurrence from simultaneous modular recurrence.

**Returns at unbounded depths for the actual logarithm remain unproved here.** The [two-denominator criterion](MEDIANT.md) can be reduced to [four fixed continued fractions](CUSPS.md). This gives a sufficient condition involving just one change in the context of the actual digits, with a stronger conclusion than squarefree divisibility. There is also a counterexample to replacing it by recurrence of the original continued fraction.

The [adjacent-denominator proof](ADJACENT.md) gives a second exact reduction. The [shifted Padé construction](SHIFTED_PADE.md) enforces the prescribed congruences at every depth for rational approximations. Their reduced denominators remain the obstacle to getting ordinary convergents.

## 1. A sufficient condition for the actual slope

Write $\theta=\log_3 2=[0;a_1,a_2,\ldots]=[0;1,1,1,2,2,3,1,5,2,23,\ldots]$. Write $v_i=(\ell_i,m_i)$ for the numerator and denominator of its ordinary convergent at index $i$, starting from $0/1$. Consider the tail starting at $a_5$. Its original predecessor is 2.

**Theorem.** Suppose that for every $L\ge1$ a copy of $a_5,\ldots,a_{4+L}$ occurs later in the expansion of $\theta$ immediately after a **1**. Then for every $m\ge2$ there are arbitrarily late indices $i$ satisfying

$$
v_i=(\ell_i,m_i)\equiv(3,5),\qquad v_{i+1}\equiv(2,3)\pmod m .
$$

In particular the single prescribed ray $(3,5)$ works through arbitrarily large prime cutoffs, including the mod-4 condition. The statement also prescribes the multiplier of the ray, the neighboring column and arbitrary prime powers. It requires no positive density of the copies.

In the [squarefree problem](RAYS.md), a hit on a ray $w$ requires $4\mid\ell_i+m_i$ and $Q_n\mid\det(v_i,w)$. It suffices to match the altered prefix modulo $4Q_n$ separately for every $n$, where $Q_n$ is the product of odd primes through $n$. Section 3 gives the corresponding alternatives for the other three rays.

## 2. Why a changed predecessor works

The fourth fixed slope in [CUSPS §2](CUSPS.md) is

$$
\alpha=\frac{2\theta-1}{5\theta-3}
       =\frac{\ln(4/3)}{\ln(32/27)}
       =[1;1,a_5,a_6,\ldots].
$$

Write $b=(1,a_5,a_6,\ldots)$ for its positive digits. The hypothesis says every prefix of $b$ occurs again in $b$. The same reasoning works modulo a fixed $m$ when copies are only congruent. Put

$$
S(a)=\begin{pmatrix}0&1\\1&a\end{pmatrix},\qquad
G_t=S(b_1)\cdots S(b_t),\qquad G_0=I .
$$

Build a strictly increasing sequence of lengths starting from any desired length. At each step choose the end of a later occurrence of the previous prefix. Each shorter prefix in this sequence is therefore a suffix of every longer one, modulo $m$. Such occurrences can start arbitrarily far out, since the same construction can be iterated.

For two selected lengths $i<j$ this gives $G_j=G_{j-i}G_i\bmod m$. There are finitely many matrices modulo $m$, so a pair has $G_i=G_j$ and hence $G_{j-i}=I$. Taking a residue class occurring infinitely often makes the differences unbounded.

The convergent frame of $\alpha$ after $t$ digits is

$$
\begin{pmatrix}1&1\\0&1\end{pmatrix}G_t .
$$

A column at index $r$ of $\alpha$ is the image of $v_{r+3}$ under $T=\left(\begin{smallmatrix}2&-1\\5&-3\end{smallmatrix}\right)$. Since $T^{-1}=\left(\begin{smallmatrix}3&-1\\5&-2\end{smallmatrix}\right)$, an identity product at time $t\ge1$ gives the asserted columns at indices $t+2,t+3$. This proves the theorem.

**A shorter finite test.** For divisibility alone, take only the bottom rows of $G_t$ up to unit scaling. These are primitive rows with $\Psi(m)=m\prod_{p\mid m}(1+1/p)$ possible projective classes, by counting primitive pairs and dividing by the number of units. Any chain of $\Psi(m)+1$ nested prefix lengths forces a collision. If $G_i,G_j$ have proportional bottom rows, right multiplication by $G_i^{-1}$ shows the bottom row of $G_{j-i}$ is proportional to $(0,1)$. Its first entry is the denominator at index $j-i-1$ of $\alpha$. This gives the ray up to a unit. The actual chain required might be much shorter if a collision occurs early.

This argument uses the nested suffix idea of [Badziahin, Bugeaud, Einsiedler and Kleinbock, §6.2, proof of Theorem 2.3](https://arxiv.org/pdf/1405.5545#page=15). Their theorem concerns the mixed Littlewood problem. Here the altered initial digits and exact matrix cancellation place a particular **ordinary convergent** on a prescribed line. The finite argument also accepts congruent digits.

**Simultaneous finite sums.** Under the exact-copy hypothesis the times can even be chosen coherently. There are increasing $t_1,t_2,\ldots$ such that for each $r\ge1$ and every nonempty finite $F\subset\{r,r+1,\ldots\}$,

$$
G_{\sum_{j\in F} t_j}\equiv I\pmod{(r+1)!}.
$$

To see this, at stage $j$ let $B=\sum_{k<j}t_k$. In the nested chain start with a length greater than $B$. Take a collision modulo $(j+1)!$ with difference $t_j>B$. Then $G_{t_j}=I$ at that modulus and the next $B$ digits copy the initial $B$ digits, since the shorter prefix occurs at shift $t_j$. Thus $G_{t_j+s}=G_s$ at that modulus for $0\le s\le B$. Strip off the largest summand repeatedly. For the original columns the corresponding indices have the fixed offset $+2$.

## 3. A simultaneous obstruction at a missed depth

Let $M=4Q_n$, $n\ge3$, and let $c\in[1,M]$ be zero modulo $Q_n$ and 3 modulo 4. Each row below specifies a word $B$ to place immediately before the same tail $a_5,a_6,\ldots$.

| Row | Ray | $B$ | Column pair from an identity product modulo $M$ |
|---|---|---|---|
| 0 | $(0,1)$ | $c-1,2,1,2$ | $(c,1),(-1,0)$ |
| 1 | $(3,1)$ | $2,2,1,2$ | $(3,1),(-1,0)$ |
| 2 | $(5,3)$ | $2,3,1,2$ | $(5,3),(-2,-1)$ |
| 3 | $(3,5)$ | $1$ | $(3,5),(2,3)$ |

For rows 1 through 3 these are the expansions and inverse matrices of CUSPS. In row 0 use $1/(c-\theta)=[0;c-1,2,1,2,a_5,\ldots]$. Its column at index $i\ge1$ is $(m_i,cm_i-\ell_i)$ by the same calculation as in row 1. This auxiliary number varies with $M$. Its first digit is a single compatible residue, namely 2 modulo 4 and $-1$ at every odd prime of the depth. In rows 0, 1 and 2 a product at time $t$ uses original indices $t-1,t$. A positive identity time has $t\ge2$ since $S(a)\ne I$ modulo $M$.

**Consequence.** If a depth is missed, there is a *single finite length* $L$ such that nowhere in the actual tail beginning at position 5 does any of the four words

$$
B,\ a_5,\ldots,a_{4+L}
$$

occur modulo $M$. Otherwise one row would have such copies at unbounded lengths by finite pigeonhole. Its altered infinite word would have every prefix occurring again modulo $M$, forcing a hit. If the infinite problem fails, the absence persists at every deeper cutoff by reduction. This is stronger than ruling out one exact word. The conclusion is one-way. Failure to see a long copy in a sample does not give a missed depth.

## 4. What the certified digits show

Scan the [first $2^{25}$ digits](FORCING.md), using the original one-based indices. Count positions where the entire context begins at or after position 5. The lengths count only the copied tail, excluding $B$.

| Exact context $B$ | At least 1 | At least 3 | At least 5 | At least 6 | Maximum | First position attaining maximum |
|---|---:|---:|---:|---:|---:|---:|
| $2,2,1,2$ | 11,877 | 475 | 4 | 0 | 5 | 11,127,464 |
| $2,3,1,2$ | 6,609 | 278 | 1 | 0 | 5 | 13,342,191 |
| $1$ | 2,361,793 | 95,857 | 758 | 1 | 6 | 9,701,242 |

The unique six-digit match in the last row is $2,3,1,5,2,23$ immediately after a 1. With congruences modulo 12 the last row reaches seven digits. The [complete scan](prefix-results.txt) includes the varying first row and all four tests at depth 23. The three actual returns through 19 in [CUSPS](CUSPS.md) are certified separately.

## 5. Why ordinary recurrence of the original digits is insufficient

There is a transcendental continued fraction sharing all $2^{25}$ certified digits of $\theta$ in which every prefix recurs infinitely often but no column ever passes the four-ray test through 23. This is a different number.

Put $M=446{,}185{,}740=4Q_{23}$ and let $W=a_1\cdots a_N$ be the certified word. It misses the test through 23. Write $[d]^+$ for the positive representative of $d$ modulo $M$ in $1,\ldots,M$. Form the block

$$
A=W,\ M,\ [-a_N]^+,\ [-a_{N-1}]^+,\ldots,[-a_1]^+,\ M .
$$

After $W$ the digit $M$ swaps the last two columns modulo $M$. The negative digits then traverse the original columns backwards, since $v_i-a_i v_{i-1}=v_{i-2}$. The last $M$ restores the identity. No new target is visited since the only extra columns $v_0,v_{-1}$ fail the sum test. Let $B$ be the same block with its last $M$ replaced by $2M$. Every concatenation of these blocks avoids all four targets through 23, even across boundaries.

Take $U_0=A$ and $U_{r+1}=U_r^{r+2}B$. The nested limit repeats every prefix infinitely often. It is not eventually periodic since at the equal-length block level there are arbitrarily long runs of $B$ and infinitely many $A$. An eventually periodic digit sequence would be eventually periodic when grouped into blocks as well.

For completeness, the limit is transcendental. The purely periodic continuations $[0;\overline{U_r}]$ are distinct from the limit and agree with it through at least $(r+2)|U_r|$ digits. Their quadratic equations have integer coefficients bounded by $\exp(O(|U_r|))$ by multiplying the digit matrices, since the alphabet is bounded. The cylinder length bound gives error $O(2^{-(r+2)|U_r|})$. If the limit were algebraic, evaluating those irreducible quadratics at it would give nonzero values bounded below by $\exp(-O(|U_r|))$ by the field norm, contradicting the error estimate. See also [the norm argument in BINARY §1](BINARY.md).

The changed predecessor in §1 is essential to this argument. Returning the unmodified matrix to the identity can return to the initial coordinate axes, both of which fail the mod-4 test.

## Reproduction

Generate the certified input as in [FORCING §4](FORCING.md), then run

~~~sh
cc -O3 -std=c17 prefix_scan.c -o prefix_scan
./prefix_scan < digits.txt | diff -u prefix-results.txt -
python -m unittest -v test_prefix
~~~

The [tests](test_prefix.py) check modular cancellation, the four column pairs, reverse traversal and the scanner against a direct small example. The open step is proving arbitrarily long copies in §1 or another sufficient condition for this particular logarithm.
