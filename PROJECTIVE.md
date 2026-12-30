# Shorter continued-fraction tests for totient oscillation

Audit and extension of [RECURRENCE.md at 92897dd](https://github.com/rbajaj5/Langlands-Local-Information/blob/92897dddffcd00d7d6fbd370714f47cb0c9bdb5b/RECURRENCE.md). The estimates used below are in [OSCILLATION.md at the same revision](https://github.com/rbajaj5/Langlands-Local-Information/blob/92897dddffcd00d7d6fbd370714f47cb0c9bdb5b/OSCILLATION.md). See [RETURN.md](RETURN.md) for the subsequent test on 65,536 columns and a sharper spacing bound. These notes were developed with AI assistance for independent review.

**What changes for the fixed slope?** A specific word already present in $\theta=\log_3 2$ would suffice if it occurred infinitely often, under the same prime-tail hypothesis as the original 1,020-ones test. Even the digits of the repeated blocks can vary. Section 5 gives a separate criterion without that hypothesis. We have no proof of either recurrence condition for $\theta$.

For an irrational $\alpha=[0;a_1,a_2,\ldots]$, let $v_i=(\ell_i,m_i)$ be its convergent columns, with $v_0=(0,1)$. Use $i\ge1$ and arbitrary powers of two $b_i\ge256$. Put

$$
P_i=\frac{3^{b_i\ell_i}-2^{b_i m_i}}{3^{\ell_i}-2^{m_i}},
\qquad \beta_i=\frac{\varphi(P_i)}{P_i},\qquad X_i=-\ln\beta_i .
$$

## 1. Audit and a density refinement

**Dimension.** The proof of §2 in RECURRENCE holds. The denominator exception has dimension at most $0.9$. For fixed cutoff and modulus there are only finitely many initial frames. [Borda, equation (3)](https://arxiv.org/pdf/2303.08504#page=2) gives the primitive column law simultaneously for all of them almost everywhere. The inverse-branch derivative ratio at most four bounds every conditional mean absolute deviation by four times the unconditional one. The strict gap between $0.3465$ and $0.347$ therefore supplies a uniform exponential moment below one after centering at $0.347$.

The order of quantifiers matters here. First fix the word length $n$, then move the dimension exponent $s$ below one. For $s\ge3/4$ the dominating series over words has sum bounded by a constant times $\zeta(3/2)^n$. Thus the contraction persists uniformly over prefixes. Multiplication telescopes the cylinder lengths and yields the summable Hausdorff cover. With the prime tail from OSCILLATION, the limiting upper mean of $X_i$ is at most $0.351$, so the lower density of $\beta_i>0.70$ is at least $1-0.351/0.355$. The dimension estimate is strict but gives no numerical value of $s$. It does not decide membership for $\theta$.

**A quantitative low density.** For any fixed $0<d<1/432$, outside a set of Hausdorff dimension below one the lower density of $\beta_i\le0.57$ is at least $d$. For instance take $d=1/433$. The exceptional set can depend on $d$.

Indeed the direction $(1,53)$ modulo 180 forces $5,7,11,17,37,257$ by the tests of §2 below, giving a product $7077888/12447281<0.57$. Its primitive frequency is $1/432$. Take the minimum $Z_n$ of this direction's frequency among the $n$ new columns over all initial frames modulo 180. It lies in $[0,1]$ and tends almost everywhere to $1/432$. The same bounded distortion argument makes all conditional means eventually larger than $(d+1/432)/2$. Apply the preceding exponential moment argument to $d-Z_n$. Outside a set of dimension below one, the averages of $Z_n$ over disjoint words have liminf at least $d$. The actual frequencies dominate them and an incomplete last word is negligible. Take the union with the original exceptional set for the simultaneous high-density assertion.

**Fibonacci test.** The published 1,020-digit argument also checks out under its explicit hypothesis. The mod-2 and mod-3 cycles have coprime lengths 3 and 4. The special frequencies at 5, 7 and 11 are $5/6$, $1/6$ and at most $2/15$. The product excluded from the first-occurrence charge is $77/16$, including 2 and 3. The displayed allowances sum to

$$
0.35787+0.00336+0.00090+0.130(0.482)+0.00138+15.3/1020
=0.44117 .
$$

This separates $98304/152915$ from $e^{-0.44117}$. The original verifier outputs were reproduced. The analytic hypothesis and infinite recurrence are separate from those computations.

## 2. Three shorter tests

**Hypothesis for §§2–4.** As in RECURRENCE §3, for $L=10^7$, $T=e^L$ and every coprime positive $(\ell,m)$ assume

$$
\sum_{\substack{p>T\\\operatorname{ord}_p(3^\ell 2^{-m})\text{ a power of two}}}\frac1p
\le\frac4{\sqrt L}+\frac{54(1+\ln L)}{L}.
$$

Order one is included. We use this only to charge less than $0.00138$ per column beyond $T$, by $c_p=\ln(p/(p-1))\le1.01/p$ there.

**Window convention.** A word $a_{r+2},\ldots,a_{r+N-1}$ of length $N-2$ uses the $N$ columns $v_r,\ldots,v_{r+N-1}$ with $r\ge1$. Both preceding columns participate. The following bounds hold for every starting pair of adjacent convergents. A single occurrence forces both values somewhere in that window.

| Word | Digits | Columns | One value at most | Another value strictly above |
|---|---:|---:|---:|---:|
| Observed, $a_{2322}$ through $a_{2808}$ of $\theta$ inclusive | 487 | 489 | $196608/336413$ | $0.585$ |
| Constructed word below | 142 | 144 | $196608/336413$ | $0.590$ |
| All ones | 190 | 192 | $98304/152915$ | $0.643$ |

For the constructed word concatenate six copies of $(5,5,1^{10},3,3,1^{10})$ and delete the first two digits. Here $1^{10}$ means ten consecutive ones. The verifier recovers the observed word from rigorous intervals for the logarithms with $a_0=0$. Its first certified window spans columns 2320 through 2808. The first 12,512 digits have longest run of ones eight.

**Directions force a low value.** Generate coefficient columns $w_0=(1,0)$, $w_1=(0,1)$ and $w_{j+2}=w_j+a_{r+j+2}w_{j+1}$. The matrix with columns $v_r,v_{r+1}$ sends $w_j$ to $v_{r+j}$. Its determinant is $\pm1$, so it permutes the directions modulo any $u$. A direction is a primitive pair up to unit scaling. Counting primitive pairs and dividing by the number of units gives

$$
\#\mathbb P^1(\mathbb Z/u)=\psi(u)=u\prod_{q\mid u,\ q\ \mathrm{prime}}(1+1/q).
$$

Take one direction for $u=1$. For other $u$ the Python verifier encodes $(x,y)$ by the least $j\ge0$ with $x+jy$ a unit and the residue $y/(x+jy)$. Such $j$ exists by the Chinese remainder theorem. The normalized first coordinate is one minus $j$ times the second, so the encoding is complete.

For $p\ge5$ call a column a hit when $g=3^\ell 2^{-m}$ has nonidentity power-of-two order modulo $p$. By the geometric sum, $p\mid P_i$ exactly when $g\ne1$ and $g^{b_i}=1$. Thus all divisors give hits, and orders dividing 256 other than one suffice for divisibility. Neither 2 nor 3 divides $P_i$.

* Both mixed words cover all 144 directions modulo 60. Hence one actual column has direction $(1,53)$. The unit multiples give hits at 5, 7 and 11 of orders dividing 256, checked directly since $p-1\mid60$. For the density refinement use 180 instead of 60 and include 37.
* The all-ones window covers all 12 directions modulo 6. The target $(1,2)$ gives odd $\ell$, even $m$ and $3\mid\ell+m$. Thus $g\ne1$ at 5 since $\ell+m$ is odd, and $g=-1$ at 7 since $\ell-2m$ is odd and divisible by 3.
* In both cases $\ell$ is odd. At 17 and 257, 3 is a nonsquare and 2 is a square. Thus $g$ is a nonsquare and $p-1\mid256$.

Multiplying the forced Euler factors proves the low bounds without the tail hypothesis.

## 3. Bounding the mean cost for every initial frame

Let $K=2^{16}$ and $R=2^{26}$. The order of the group generated by 2 and 3 modulo $p$ is $d_p=h_pt_p$, with $h_p$ odd and $t_p$ a power of two. In a generator of this group the exponent of $g$ is a surjective linear form modulo $d_p$. Modulo any divisor it remains surjective and hence can be completed to an invertible coordinate change. Its zero set on primitive pairs is one projective direction. A hit requires zero modulo $h_p$ and nonzero modulo $t_p$. Primes with $t_p=1$ contribute nothing.

**Small primes through $K$.** Write $n_h(A)$ for the number of coefficient columns in direction $A$ modulo $h$, and $n_{h,t}(A,B)$ for the simultaneous count in directions $A,B$. For each prime bound the hit count by

$$
\max_{A\bmod h_p}\left(n_{h_p}(A)-\min_{B\bmod t_p} n_{h_p,t_p}(A,B)\right).
$$

If some $B$ is missing in a fiber the minimum is zero. This removes the identity even when one cannot recover the starting frame. The verifier multiplies by the repository's upward-rounded $c_p$ in units of $10^{-12}$.

**Medium primes $K<p<R$.** Use only the largest prime power $q$ dividing $h_p$, taking $q=1$ for $h_p=1$. All hits occupy one direction modulo $q$. Group the weights $\lceil10^{12}/(p-1)\rceil$ by $q$ and multiply by the largest direction count. The C17 program sieves blocks of 32,768 odd integers, groups equal prime powers and counts directions using the exact shortcuts in §6.

**Above $R$.** For the first occurrence of each prime through $T$, charge at most $\ln(2L/31)<13.4$ in total. Indeed [Rosser and Schoenfeld (3.28), (3.30)](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=7) give $\prod_{p\le R}p/(p-1)>31$ and $\prod_{p\le T}p/(p-1)<2\ln T$.

For a mixed word, charge all $h_p=1$ to $A_R<0.0009$ per column. For $h_p>1$ the spacing lemma of OSCILLATION §2 gives $h_p\mid|\det(v_i,v_j)|\le m_j/m_{i+1}$ at successive hits $i<j$. Multiplication bounds the repeat count by $\ln(m_{\mathrm{last}}/m_{r+1})/\ln h_p$. Starting the denominator recurrence at $1,1$ bounds this ratio of denominators from above since $m_r/m_{r+1}\le1$. Write $H$ for the bit length of the resulting final term. OSCILLATION §5 gives $D_R=\sum_{p>R,h_p>1}c_p/\ln h_p<0.130$. With $S_1,S_2$ the two integer totals, the mixed-word bound is

$$
\overline X <
\frac{10^{-12}(S_1+S_2)+0.130(0.694)H+13.4}{N}
+0.0009+0.00138 .
$$

For the all-ones row replace $0.130(0.694)H/N+0.0009$ by $0.0066$ from §4.

| Word | $H$ | $S_1$ | $S_2$ | Upper mean, rounded up |
|---|---:|---:|---:|---:|
| Observed | 813 | 172259160388010 | 1853765572453 | 0.535740 |
| Constructed | 127 | 49611380722743 | 838909904276 | 0.525254 |
| All ones | 133 | 68531757489537 | 799223763524 | 0.438871 |

Some column has $X_i$ below the bound. The verifier compares $e^{-\overline X}$ to the stated thresholds by using the upper bounds in the degree-11 Taylor lower bound for the exponential at a negative argument.

**The actual finite window is stronger.** For $\theta$ and columns 2320 through 2808 the final denominator $M$ has 4,758 bits. Replace $T$ by $M^4$. The first-occurrence charge is now at most $\ln(8\ln M/31)<6.75$, and the tail beyond $M^4$ is at most $3/M$ per column by OSCILLATION §2. This gives $\overline X<0.520761$. Hence this particular window has both $\beta_i\le196608/336413$ and $\beta_j>0.594$ **without the uniform tail hypothesis**. This is an existence bound for the high value.

**A test allowing different words.** Any sequence of 487-digit windows starting arbitrarily late, each covering all 144 directions modulo 60 with $H\le813$ and $S_1+S_2\le174113000000000$, works under the hypothesis in §2. Substitution gives the same $0.585$ threshold. The words need never be identical. In particular, recurrence of $\theta$ to its own initial cylinder of length 2808 under the Gauss map would suffice, since that forces the indicated subword. Infinite returns to that cylinder are not established here.

## 4. A Fibonacci bound specifically for repeats

In the all-ones case take $N=192$. Two columns at distance $j$ have determinant of magnitude $F_j$, with $F_1=F_2=1$. Fix the first hit of each prime $p>R$ as origin. Every further hit has a different distance $1\le j<N$ and requires $h_p\mid F_j$. Thus the total repeat cost is bounded by

$$
\sum_{j=1}^{N-1}\ \sum_{\substack{h\mid F_j\\ h\ {\mathrm{odd}}}} W(h),
\qquad
W(h)=\sum_{\substack{p>R,\ h_p=h\\t_p>1}}c_p .
$$

This includes $h=1$. For a fixed possible group order $d=2^k h$, $k\ge1$, all these primes divide $2^d-1$ and are $1+ud$ for distinct positive integers $u$. There are at most $d/26$ of them, and none for $d<26$. Using $c_p\le1/(p-1)$, their total cost for this $d$ is at most

$$
\min\left(\frac d{26R},\frac{1+\ln(d/26)}d\right)\quad(d\ge26).
$$

Summing $(1+\ln d)/d$ over $k\ge1$ gives $W(h)\le(3+\ln h)/h$. A second bound uses $D=2^{17}$. Sum the first estimate for $d\le D$, then use the decreasing second estimate at $D,2D,4D,\ldots$ for the remaining orders. Since $D/26<2^{13}$,

$$
W(h)\le\frac{2D}{26R}+\frac{2(1+14\cdot0.694)}D<0.00032 .
$$

Write the odd part of each $F_j$ as $AB$, with $A$ containing all prime powers supported on primes below $2^{20}$. For each divisor of $A$ use the smaller bound for $W$. The number of prime factors of $B$ with multiplicity is at most $t=\lfloor\operatorname{bitlength}(B)/20\rfloor$. Consequently $\sum_{b\mid B,b>1}1/b\le(1+2^{-20})^t-1\le 2t/2^{20}$, the last inequality checked for each $t$ encountered. The omitted terms for this $j$ cost at most

$$
(3+\ln F_j)\left(\sum_{a\mid A}1/a\right)\frac{2t}{2^{20}}.
$$

Using $\ln x<0.694\operatorname{bitlength}(x)$ and rounding up gives at most $1218395692383\cdot10^{-12}$ over the entire window, less than $0.0066$ per column. This pays for repeats at all large primes without a continuous growth bound for the Fibonacci sequence.

## 5. A recurrence test without a uniform prime tail

Fix one row of the table, allowing the variable-word version of the observed row. Suppose there are finite collections of pairwise disjoint qualifying windows with total number of selected columns $S\to\infty$ and final denominator $M$ such that

$$
\ln M\le1000 S .
$$

Then the liminf is at most the low threshold and the limsup exceeds the high threshold in that row, **without** the hypothesis in §2. The windows can have gaps. It even suffices to check the target direction on the actual columns instead of covering every direction, provided the cost bounds for the row are retained.

Take $J=2^{22}$ and $T_0=2^J$. In each window use exactly the previous bounds through $R$ and for repeats up through $T_0$. First occurrences in $(R,T_0]$ now cost at most $\ln(2J\ln2/31)<12.2$ per window.

For clarity, the estimates from OSCILLATION §5 give

$$
A_{T_0}+D_{T_0}<4/J .
$$

Indeed in $2^j<p\le2^{j+1}$ with $j\ge J$, the part with $h_p<2^{j/2}$ contributes in total over these intervals at most $(2/3)2^{-J/8}/(1-2^{-1/8})$ by its equation (5), since $1/\ln h_p<1$ for odd $h_p>1$. On the rest, use $1/\ln h_p\le 2(1+1/J)/\ln p$. Partial summation as in that section bounds this contribution, with $u=J\ln2$, by

$$
(1+2^{-J})\,2(1+1/J)\left(\frac1u+\frac2{3u^3}\right).
$$

Adding the two estimates gives the displayed bound using $\ln 2>0.693$.

Above $T_0$ apply the spacing argument once across the ordered union of the selected columns. For large enough collections $M^4>T_0$. First hits through $M^4$ cost $O(\ln\ln M)$ globally. All primes with $h_p=1$ cost at most $S A_{T_0}$ and repeats with $h_p>1$ cost at most $D_{T_0}\ln M$. The remaining tail costs at most $3S/M$. Dividing by $S$ bounds the contribution above $T_0$ by $4000/J+o(1)<0.001$ eventually. This replaces $13.4/N+0.00138$ by the smaller $12.2/N+0.001$. The fixed margin in the mean forces a high value bounded away from the threshold arbitrarily far out, since any finite prefix contributes a vanishing fraction. Each disjoint window supplies a low value.

This is a tradeoff. A single qualifying word occurring infinitely often could still have arbitrarily sparse occurrences. The extra growth condition is used only in this version.

## 6. Reproduce the checks

Run with a C17 compiler and Python 3.10 or later from the repository root, with assertions enabled. The original two comparisons and the new comparison should all produce no differences.

~~~sh
(python order_tail.py && python oscillation.py) | diff -u oscillation-results.txt -
python fibonacci_runs.py | diff -u recurrence-results.txt -
cc -O3 -std=c17 window_weights.c -o window_weights
python projective_windows.py ./window_weights | diff -u projective-results.txt -
~~~

The search for short words was exploratory. The certificates concern the listed words, with no optimality claim. They do not verify an infinite-orbit assertion, the external analytic hypothesis, or a numerical dimension exponent.

### Faster verification on several CPU cores

On x86-64 with GCC, the following enables both inline assembly and OpenMP. Omit the assembly flag on other CPUs. Omit the OpenMP flag for a serial build. The default C17 command above needs neither extension.

~~~sh
cc -O3 -std=c17 -fopenmp -DWINDOW_X86_64 window_weights.c -o window_weights_fast
OMP_NUM_THREADS=6 python projective_windows.py ./window_weights_fast | diff -u projective-results.txt -
python -m unittest -v test_projective_windows
cc -O3 -std=c17 -DWINDOW_X86_64 window_arithmetic_test.c -o window_arithmetic_test
./window_arithmetic_test
~~~

The driver computes the certified prefix through digit 2808 used by these three tests. The longer run-length survey is in RECURRENCE. While the C child handles the medium primes, the driver evaluates the small primes. The printed certificate and the arguments accepted by the C program are unchanged. Adjust the worker count to the available cores. Each worker has its own direction counter and integer partial sums. Any addition order gives the same answer because the sums are nonnegative and bounded above by $1024\sum_{K<p<R}\lceil10^{12}/(p-1)\rceil<2^{63}$.

**Prime screening.** The subgroup generated by 2 and 3 can have odd order only when both are squares. For primes above 3 the supplementary laws and quadratic reciprocity give $p\equiv\pm1\pmod{24}$ for that intersection. At $-1$ the squares have odd order, so the prime contributes nothing. At $+1$ test both generators against the odd part of $p-1$. For surviving primes the largest odd prime power $r^e$ in $p-1$ also divides the group order if either generator raised to $(p-1)/r$ differs from one. Only when both equal one is full order reduction needed.

**Combining weights.** Store $q<2^{16}$ directly. Larger prime powers use a table with $2^{19}$ slots and linear probing. Each occupied 64-bit slot stores $q$ in 25 bits, a 13-bit base field (zero for prime $q$) and a 26-bit weight. For $q=r^e$ with $e\ge2$, $r\le\sqrt q<8192$. Every contributing prime is $1+2uq$ with $u\le512$, so the total rounded weight for such a large $q$ is at most

$$
\frac{10^{12}}{2\cdot 2^{16}}(1+\ln512)+512<2^{26}.
$$

The program checks for overflow and keeps a free slot to terminate probing. It groups equal keys before the parallel loop. No sorting or dynamic resizing is required.

**Counting directions.** For each column choose a unit coordinate $d_j$ and call the other one $t_j$. Record which coordinate was chosen. In a fixed chart, instead of dividing $t_j$ by $d_j$, the C program computes

$$
t_j\left(\prod_{i<j}d_i\right)\left(\prod_{i>j}d_i\right)\pmod q.
$$

This multiplies all ratios by the same unit, preserving equality. A forward pass and a reverse pass suffice. For all ones, if $z$ is the first positive zero of $F_j$ modulo $q$, positions in a direction are spaced by $z$ and the maximum is $\lceil N/z\rceil$. If no zero occurs before $N$, the maximum is one.

**Small moduli.** Python reuses labels for prime powers across composite odd moduli by the Chinese remainder theorem. The unit coordinates for each prime power are inverted in one batch. For constant digit $a$, replace $F_j$ by $S_0=0$, $S_1=1$, $S_{j+2}=aS_{j+1}+S_j$. Two columns $j$ steps apart have determinant of magnitude $S_j$. At the first zero $z(u)$ modulo $u$, the recurrence matrix raised to that power is scalar and invertible. Thus each occupied class modulo $h$ has step $z(h)$. Along it the directions modulo $t$ cycle through $z(t)/\gcd(z(t),z(h))$ classes. Only if this equals $3t/2$ does a row of length $m$ require subtracting $\lfloor m/(3t/2)\rfloor$ for the identity. The resulting count is nondecreasing in $m$, so the longest row suffices. For the divisor calculation in §4, a gcd against each block of primes screens out primes dividing none of the Fibonacci terms.

### Optional x86-64 assembly

The default build remains portable C17. On x86-64 with GCC or Clang, add the flag below to enable the inline unsigned multiply in the modular arithmetic. The Python driver accepts either binary.

~~~sh
cc -O3 -std=c17 -DWINDOW_X86_64 window_weights.c -o window_weights_asm
cc -O3 -std=c17 -DWINDOW_X86_64 window_arithmetic_test.c -o window_arithmetic_test
./window_arithmetic_test
python projective_windows.py ./window_weights_asm | diff -u projective-results.txt -
~~~

**Why one multiply suffices to estimate a quotient.** For each odd modulus $1<p<2^{26}$, set $m=\lfloor(2^{64}-1)/p\rfloor=\lfloor2^{64}/p\rfloor$. The equality uses oddness. The assembly instruction MUL returns the full unsigned product $xm$ in two 64-bit registers. For $0\le x<2^{64}$ the high half $h$ satisfies

$$
0\le x/p-xm/2^{64}<1,\qquad
h=\lfloor xm/2^{64}\rfloor\in\{\lfloor x/p\rfloor-1,\lfloor x/p\rfloor\}.
$$

Consequently $x-hp$ is in $[0,2p)$ and congruent to $x$ modulo $p$. Computing that difference modulo $2^{32}$ recovers it exactly. Intermediate products keep either representative. The algorithm subtracts $p$ when necessary before comparing a power to one or encoding a direction. For a prime modulus, the program tests a coordinate after multiplying by the current prefix product, a unit. A result of 0 or $p$ denotes zero. For a higher prime power, test the coordinate directly modulo its base prime. The $q=1$ case returns before computing a reciprocal.

Products in modular powers stay below $2^{54}$. Column coordinates are reduced when a new value exceeds $2^{32}-1$. With digits at most $2^{31}-1$, each update stays below $2^{63}$. Since $q<2^{25}$, products of a coordinate with a reduced prefix or suffix stay below $2^{58}$. The arithmetic test compares reductions and powers with ordinary C division and direction counts with an independent quadratic determinant test. Compile the test by itself because it includes the implementation directly.
