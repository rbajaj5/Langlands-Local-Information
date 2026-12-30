# Can the digit test force one prescribed direction?

**The unbounded-depth assertion for $\theta=\log_3 2$ remains unproved here.** We give an exact test using just two lists of denominators, a way to recover strong returns from counts of large partial quotients, and a sufficient condition that compares counts one fixed prime at a time. None assumes a random model for the digits.

The finite calculation illustrates a trap. Through 19 the four signed counts are $(-1,0,1,0)$. They sum to zero, although there are **four returns**. Inverting the counts separately gives $(2,0,1,1)$. One row has signed count zero and a genuine return.

[Output](divisor-results.txt) · [C screen](divisor_scan.c) · [Exact arithmetic](divisor_sieve.py) · [Independent small tests](test_divisor_sieve.py)

## 1. What has to recur?

For a prime cutoff $z\ge5$ let $Q$ be the product of the odd primes through $z$ and $M=4Q$. Use the following rows from [the exact partial-quotient criterion](ULTRAFILTER.md). The column $(\ell,m)$ represents an ordinary convergent of $\theta$.

| Row | Direction $w$ | $(P,q)$ | $y$ | $c$ |
|---|---|---|---|---|
| 0 | $(0,1)$ | $(\ell,m)$ | $\theta$ | $Q(3Q\bmod4)$ |
| 1 | $(3,1)$ | $(\ell,m)$ | $\theta$ | $3$ |
| 2 | $(5,3)$ | $(m,2m-\ell)$ | $1/(2-\theta)$ | $3$ |
| 3 | $(3,5)$ | $(\ell,2\ell-m)$ | $\theta/(2\theta-1)$ | $3$ |

A **return** in this row is an ordinary convergent $P/q$ of $y$ with $q>1$ and $M\mid cq-P$. It imposes $4\mid\ell+m$ and $Q\mid\det((\ell,m),w)$ for the **same** direction. Write $\xi_K=(c-y)/K$, keeping $c$ fixed within a calculation even as $K$ varies.

For an ordinary convergent $R/N$ of $\xi_M$ with $N>1$, $\gcd(N,M)=1$, previous denominator $s$ and next digit $a$, put $h=(-sN^{-1}\bmod M)$ in $[0,M)$. The exact test is

$$
a\ge M+h,\qquad q=N,\qquad P=cN-MR.
$$

It recognizes a return in both directions. To force a return one needs an occurrence of the inequality with its denominator conditions.

If there are returns at unbounded cutoffs, one row works at unbounded cutoffs by the pigeonhole principle. Its tests are nested, including row 0 by CRT. No prescribed direction is a convergent at positive index. Indeed $0/1$ is excluded, $3/1$ and $5/3$ exceed 1, and $3/5$ lies strictly between the consecutive convergents $1/2$ and $2/3$ with denominator smaller than the next denominator 8. Thus each relevant determinant is nonzero. It follows that the same row has arbitrarily late returns at **each fixed cutoff**. The converse is immediate.

## 2. Exact recognition from two denominator lists

Let $q>1$ occur as a denominator of both $y$ and $\xi_M$, with respective successor denominators $q_+$ and $N_+$. Such a match is a return exactly when

$$
\frac1{q_+}+\frac{M}{N_+}\le1.
$$

Indeed a return gives $N_+>Mq$ by the digit test, so the sum is less than $2/q$. Conversely the integer $P+MR-cq$ has absolute value strictly smaller than the displayed sum, by the two convergent error bounds. It must vanish. For $q\ge M$ the test is automatic since both successors are at least $q+1$.

Thus the original question is equivalent to asking whether one row has infinitely many common denominators at each fixed cutoff. This comparison uses neither the numerator residues nor the auxiliary shears of [MEDIANT](MEDIANT.md).

### How close is close enough?

Write $\|x\|$ for distance to the nearest integer and $\delta_y(H)=\min_{1\le j\le H}\|jy\|$. Suppose $q,N\ge X\ge M$ are denominators of $y,\xi_M$ respectively and

$$
|q-N|\le H,\qquad \frac{M+1}{X}\le\delta_y(H).
$$

Then $q=N$ and the match is a return. Indeed

$$
\|(q-N)y\|\le |qy-P|+|Ny-(cN-MR)|<\frac{M+1}{X}.
$$

Two useful choices of scale follow.

* If $u<v$ are consecutive denominators of $y$ with $u\ge2$, take $H=v-1$ and $X=(M+1)(u+v)$. In fact $\delta_y(v-1)=\|uy\|>1/(u+v)$. To see minimality, expand any integer column of denominator in $[1,v)$ in the basis of these two convergents. The coefficient of the first is nonzero. Either the second coefficient vanishes or their signs are opposite, in which case the signed approximation errors reinforce. The lower bound follows from the continued fraction error formula. This gives a tolerance of order $X/(M+1)$ on infinitely many scales.
* For **these logarithmic slopes**, at every $H\ge1$ one can take $X=2(M+1)(5H)^{13.3}$. The exponent can be reduced to $7.616$ for sufficiently large $H$.

For the second assertion let $k$ be nearest to $jy$ for $1\le j\le H$, so $1\le k\le3j$. After clearing the logarithmic denominator, $jy-k$ has numerator $b_1\log 2+b_2\log 3$ with coefficient pair

$$
(j,-k),\qquad (k,j-2k),\qquad (j-2k,k)
$$

in the three distinct slopes, respectively. The positive denominators $\log 3,\log(9/2),\log(4/3)$ are all less than 2. Put $B=\max(|b_1|,|b_2|)\le5H$. [Rhin's estimate as quoted by Waldschmidt, p. 12-4](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/LIL.pdf#page=106) bounds the absolute numerator below by $B^{-13.3}$ for $B\ge2$, and by $B^{-7.616}$ for sufficiently large $B$. At $B=1$ the numerator has absolute value at least $\log(3/2)$. Finitely many small coefficient pairs do not affect the eventual bound since each nonzero form has fixed positive absolute value. This proves the claimed tolerances. The estimates force equality **if** the two lists come close. They give no lower bound on how often that happens.

## 3. Recovering strong returns from counts alone

For an irrational $x$ and a reduced fraction $P/q$ define

$$
H_x(P/q)=\frac1{q|qx-P|}.
$$

At a convergent with previous denominator $u$, next complete quotient $B$ and next digit $a$, this equals $B+u/q\in(a,a+2)$. Use $u=0$ at the initial convergent. Conversely $H_x>2$ implies a convergent by [Legendre's theorem](https://webspace.science.uu.nl/~beuke106/getaltheorie/getalscript.pdf#page=88).

Fix $t\ge2$ and a real cutoff $X\ge1$.

* $F_M(t,X)$ counts returns of $y$ with $q\le X$ and $H_y>t$. Call these **strong** at threshold $t$.
* $G_K(T,Y)$ counts **all** ordinary convergents $R/N$ of $\xi_K$ with $N\le Y$ and $H_{\xi_K}>T$. Include denominator one. No congruence or coprimality filter is applied beyond the fraction already being reduced.

Take all counts to be zero below denominator one. With $\mu$ the Möbius function, set

$$
C_M(t,X)=\sum_{d\mid\operatorname{rad}M}\mu(d)G_{M/d}(tMd,X/d).
$$

**Cancellation and inversion.** We have the finite identities

$$
\boxed{C_M(t,X)=\sum_{d\mid\operatorname{rad}M}\mu(d) F_M(td^2,X/d)}
$$

and

$$
\boxed{F_M(t,X)=\sum_{\substack{b\le X\\ p\mid b\ \Rightarrow\ p\mid M}}C_M(tb^2,X/b).}
$$

The latter sum includes $b=1$. A nonzero $C_M$, even a negative one, proves a strong return. A zero $C_M$ by itself proves nothing about absence.

**Proof.** For $K=M/d$ the map $P/q\mapsto(cq-P)/(Kq)$ is a bijection on rationals. Put

$$
\Delta=cq-P,\quad k=\gcd(K,\Delta),\quad g=K/k,\quad R=\Delta/k,\quad N=gq .
$$

Since $\gcd(q,\Delta)=1$, this is the reduced image, and

$$
H_{\xi_K}(R/N)=\frac K{g^2}H_y(P/q).
$$

Thus the conditions for a term of $G_{M/d}$ are precisely

$$
(dg)q\le X,\qquad H_y(P/q)>t(dg)^2.
$$

Both sides automatically give ordinary convergents by Legendre. This lets us group the sum by the **same reduced fraction** $P/q$ of $y$.

If $M\nmid\Delta$, choose a prime $p\mid M$ with $v_p(\Delta)<v_p(M)$. Pair each squarefree $d$ prime to $p$ with $pd$. The quantity

$$
dg=\frac M{\gcd(M/d,\Delta)}
$$

is identical in the two terms. Their signs are opposite. This cancels the entire contribution, including at the denominator boundary. If $M\mid\Delta$ then $g=1$ for every $d$, giving precisely the first identity. No denominator-one convergent of any $y$ has numerator $3\bmod4$.

Substitute the first identity into the second. For a product $n=bd$ supported on primes of $M$, the coefficient of $F_M(tn^2,X/n)$ is $\sum_{d\mid n}\mu(d)$, which is 1 for $n=1$ and zero otherwise. This proves inversion.

### A test involving only counts of next digits

Use $t=2+1/M$. For each $b,d$ in the two sums let $T=(2M+1)b^2d$. On $\xi_{M/d}$ count all next digits at denominators $N\le X/(bd)$ with

* $a\ge T$ for the lower count $A$,
* $a\ge T-1$ for the upper count $B$.

The height inequalities give $A\le G_{M/d}(T,X/(bd))\le B$. For a lower bound take $A$ on positive terms and subtract $B$ on negative terms. Reverse these choices for the upper bound. In particular a **positive lower bound after inversion**, at unbounded cutoffs even with a different row each time, suffices for the original assertion. These bounds use counts rather than individual denominator residues. They need common denominator cutoffs, not equal numbers of digits in different streams.

The restriction $t\ge2$ matters. A rational with height between 1 and 2 can be an intermediate fraction. Simply setting $t=1$ in the displayed count would admit these false positives. See [THRESHOLD](THRESHOLD.md) for the explicit near misses.

## 4. What failure at a single depth would force forever

Here is a different sufficient condition. It needs no uniform estimate over a growing list of primes.

Take an arbitrary integer $r=r(z)$ tending to infinity with $r\le z$. For each row put

$$
J=\operatorname{lcm}(1,\ldots,r),\qquad L=MJ,\qquad b_p=p^{1+v_p(J)}\quad(p\le z).
$$

Each $b_p$ divides $L$ and is greater than $r$. In particular $r$ may grow as slowly as desired. For example $r=\lfloor\sqrt{\log M}\rfloor$ gives $\log J\le r\log r=o(\log M)$.

For a common cutoff $X>L$ count ordinary convergents as follows.

| Count | Slope | Denominator range | Next digit |
|---|---|---|---|
| $A$ | $\xi_L$ | $L<N\le X$ | $a\ge2L$ |
| $B_p$ | $\xi_{L/b_p}$ | $L/b_p<N'\le X/b_p$ | $a'\ge2Lb_p$ |

**Fixed-prime obstruction.** If this row has no return at a single cutoff $z_0$, then for every $z\ge z_0$ and every such $X$,

$$
\boxed{ A\le\sum_{p\le z_0} B_p. }
$$

In particular it suffices to find one sequence of cutoffs $z\to\infty$ and $X=X(z)$ with $A>0$ and $B_p/A\to0$ for every **fixed** prime $p$. A different favorable sequence for each prime is insufficient for this argument. The row may vary along the sequence, since one row occurs on a subsequence tending to infinity.

**Proof.** For $R/N$ counted by $A$ set $g=\gcd(N,L)$. Pull back to the reduced fraction

$$
P/q=(cN-LR)/N,\qquad P=(cN-LR)/g,\qquad q=N/g>1 .
$$

Then $H_y=(g^2/L)H_{\xi_L}>2g^2$, so $P/q$ is an ordinary convergent, and $L/g\mid cq-P$. Let $M_0$ be the modulus at $z_0$. The shift $c$ at $z$ reduces to the shift at $z_0$. Hence absence of a return forces $M_0\nmid L/g$. At some $p\le z_0$ this requires $v_p(g)>v_p(J)$, so $b_p\mid N$.

Fix such a prime and write $b=b_p$. Scaling the slope by $b$ takes $R/N$ to $R/(N/b)$. If $R_0/s$ is its original predecessor and $D$ the original next complete quotient, put $j=\lfloor bs/N\rfloor$. The new predecessor and complete quotient are

$$
(bR_0-jR,\ s-jN/b),\qquad D'=bD+j.
$$

Indeed the determinant is unchanged, the new previous denominator lies strictly between 0 and $N/b$ by coprimality and $N/b>1$, and substitution gives $b\xi_L$. As in [the exact digit proof](ULTRAFILTER.md), the unimodular frame with this determinant sign and $D'>1$ certifies a convergent. Its next digit is

$$
a'=ba+\lfloor b(D-a)\rfloor+j\ \ge ba.
$$

For each $p$ the map is injective. Every term counted by $A$ is therefore covered by at least one of the indicated $B_p$. Dividing by $A$ and using the **finite** sum proves the assertion.

### A one-slope version using intervening digits

Take the positions counted by $A$ as vertices. Fix an integer $s_0\le z$. Join $i<j$ if no $b_p$ for $p\le s_0$ divides

$$
|R_iN_j-R_jN_i|=K(a_{i+2},\ldots,a_j),
$$

where the $a_k$ are the digits of $\xi_L$. The continuant $K$ has initial values $K(\varnothing)=1$, $K(x)=x$, and appending $x$ multiplies the current value by $x$ and adds the preceding value. The determinant formula follows from the column recurrence starting with consecutive columns of determinant $\pm1$.

If the row misses $s_0$, color each vertex by one offending prime from the proof. Two vertices of the same color have both denominators divisible by $b_p$, hence cannot be adjacent. Thus **a clique of size $\pi(s_0)+1$ forces a return through $s_0$**, where $\pi$ counts primes. More generally a chromatic number exceeding $\pi(s_0)$ suffices. If $s_0$ tends to infinity and the chromatic numbers are unbounded, failure at any fixed $z_0$ would eventually give a coloring with at most $\pi(z_0)$ colors, a contradiction. This version needs no observations on the other slopes. Unbounded chromatic numbers for the logarithm have not been established.

### An actual four-vertex certificate

Take row 0 at $s_0=z=5$, $M=60$, $c=15$, $r=2$, $L=120$. The three forbidden divisors are $4,3,5$. In $\xi_{120}=(15-\theta)/120$ the following positions use index 0 for the integer part.

| Convergent index $i$ | 166 | 181 | 610 | 2404 |
|---|---:|---:|---:|---:|
| Next digit $a_{i+1}$ | 582 | 251 | 452 | 356 |

All four digits exceed 240. All denominators exceed 120 already by Fibonacci growth. In lexicographic order on the six pairs the intervening continuants modulo 60 are

$$
34,\quad23,\quad41,\quad29,\quad1,\quad59 .
$$

None is divisible by 4, 3 or 5. A clique of four vertices needs four colors, so **a row 0 return through 5 is forced** even before checking the individual denominator residues. Pulling the four back identifies exactly one return among them, at original index 169 from auxiliary index 166. The test expands the auxiliary slope directly between rational endpoints. This example illustrates the mechanism at a small cutoff.

## 5. Certified calculation through 23

We use the [certified prefix](DIGITS.md) of $2^{26}$ positive digits of $\theta$. To leave room for forward enclosures, in each row $X$ is the transformed denominator at original index **67,108,800**, 64 before the end. We use $t=2+1/M$. Each vector is in row order 0 to 3.

| Prime cutoff | Signed $C_M$ | Inverted $F_M$, both digit bounds | All returns by direct congruence |
|---|---|---|---|
| 17 | $(2,13,8,6)$ | $(9,24,12,17)$ | $(14,26,19,25)$ |
| 19 | $(-1,0,1,0)$ | $(2,0,1,1)$ | $(2,0,1,1)$ |
| 23 | $(0,0,0,0)$ | $(0,0,0,0)$ | $(0,0,0,0)$ |

At 17 the inversion detects 62 of 84 returns. At 19 it recovers all four, at indices 8,468,215, 11,386,189, 20,961,731 and 54,426,514. In row 3 the single return contributes both a positive and a negative term at $b=1$. At 23 absence in this prefix follows from the direct check. A zero strong count would not exclude weak returns. See [THRESHOLD](THRESHOLD.md) for the separate scan through index 67,108,864.

### How the computation avoids expanding hundreds of huge continued fractions

The large calculation **reindexes** the auxiliary events by the columns of $y$. Only the smaller tests expand all auxiliary slopes independently. The [output](divisor-results.txt) reports lower digit counts $A$, exact height counts $G$ and upper digit counts $B$ separately for each sign at $b=1$, then the signed interval and the inverted interval.

1. **Screen.** Even the upper digit count in §3 requires $H_y>2(bdg)^2$ since $T-1\ge2Mb^2d$. At original index $i\ge4$, $H_y<a_{i+1}+2$. The integer $M_{17}/\gcd(M_{17},\Delta)$ divides $dg$ for every tested cutoff by §3 and the compatibility of the shifts. The [C program](divisor_scan.c) keeps any index where the necessary inequality with this smaller divisor holds for some row. This uses the odd determinants and $\ell+m$ modulo 4. The earlier transformed convergents are harmless. None returns, their next digits are at most 2, and $dg\ge2$ for a nonreturn. The screen retains 208 indices.
2. **Denominator cutoff.** All retained indices are at least 64 steps before the cut. In 64 steps a denominator grows by a factor at least $F_{65}$, for Fibonacci numbers starting at $F_0=0,F_1=1$. Every digit in the input fits in 32 unsigned bits. Thus $2(bdg)^2<a_{i+1}+2$ forces $bdg<F_{65}$, and $bdgq\le X$ is automatic at every counted event. Columns after the cut cannot contribute.
3. **Digit recovery.** Write $(P_0,u)$ for the previous column of $y$, $\rho=u/q$, $B$ for the forward complete quotient and $U=cu-P_0$. With $k,g,R,N$ as in §3 choose $j_0\equiv-UR^{-1}\pmod g$ (zero for $g=1$), and put

$$
j=j_0-g\left\lfloor\frac{k\rho+j_0}{g}\right\rfloor,\qquad
s=ku+jq,\qquad R_0=\frac{U+jR}{g},\qquad D=\frac{kB-j}{g}.
$$

Then $0\le s<N$, $Rs-NR_0=\pm1$ and substitution gives $\xi_K=(RD+R_0)/(ND+s)$. Here $N>1$ so $s>0$. At an event $H_{\xi_K}=D+s/N>2$, hence $D>1$ and the next digit is $\lfloor D\rfloor$. Only residues of the two columns modulo $M$ enter the modular calculation. [Python](divisor_sieve.py) encloses $B,\rho$ with rational endpoints using at most 64 digits in each direction. It fails on an unresolved comparison. The denominator ratios at original index 3 are $2/3,2/3,3/4,0$.

For the inverse, a digit $a'$ can enter the upper bound only if $(2M+1)db^2\le a'+1$. This truncates the sum over $b$ before filtering by prime support. Negative terms exchange the upper and lower bounds. The script compares the result to a direct count and checks the recovered digits at strong returns against [digit_witness.py](digit_witness.py).

### Reproduction

Generate the digits as in [LOG_RETURN §5](LOG_RETURN.md). Use Python 3.10+ with assertions enabled and a C17 compiler. The script checks SHA-256 digests for both input files.

~~~sh
set -e
python3 -m unittest -v test_divisor_sieve
cc -O3 -std=c17 -Wall -Wextra -pedantic divisor_scan.c -o divisor_scan
./divisor_scan < digits.txt > screen.txt
python3 divisor_sieve.py digits.txt screen.txt > counts.txt
diff -u divisor-results.txt counts.txt
~~~

## 6. The remaining question

A proof could show that the two lists in §2 come close on unbounded depths, that the inverted lower count in §3 is positive there, or that the finite-prime covering inequality in §4 must fail for each proposed obstruction. These are distinct targets. Only the common-denominator formulation is claimed equivalent to the full problem. [ALMOST](ALMOST.md) constructs a different slope sharing the entire certified prefix that misses all four directions through 23 forever, despite infinitely many unit candidates missing the exact test by one at every deeper cutoff. The specific arithmetic of the logarithm is essential to any argument going beyond the prefix and those near misses.
