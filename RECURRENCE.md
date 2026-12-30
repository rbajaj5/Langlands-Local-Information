# Totient oscillation, Hausdorff dimension and Fibonacci recurrence

This note checks the [original oscillation argument](https://github.com/rbajaj5/Langlands-Local-Information/blob/6713b8b014b5e7bae2c804ff08354a049f2bc75d/OSCILLATION.md) at commit 6713b8b and gives two further results. We use regular continued fractions of irrational slopes in $(0,1)$ and powers of two $b_i\ge256$. Write $v_i=(\ell_i,m_i)$ for the numerator and denominator of the $i$th convergent, starting at $v_0=(0,1)$.

* The exceptional slopes for the positive-density theorem have Hausdorff dimension strictly below one. This part uses no uniform prime-tail hypothesis.
* Under the explicit uniform tail estimate stated in §3, **one run of 1,020 digits equal to 1** forces two separated values, regardless of the starting convergents. Infinite recurrence of that finite word would suffice.

**The infinite classification for $\log_3 2$ remains unresolved.** Both results concern the scalar $\beta_i=\varphi(P_i)/P_i$, with $P_i=(3^{b_i\ell_i}-2^{b_i m_i})/(3^{\ell_i}-2^{m_i})$ and $X_i=-\ln\beta_i$.

[Corrected argument](OSCILLATION.md) · [Hausdorff dimension](#2-a-smaller-exceptional-set) · [Fibonacci criterion](#3-a-finite-word-sufficient-for-a-separation) · [Verifier](fibonacci_runs.py) · [Output](recurrence-results.txt)

See [PROJECTIVE.md](PROJECTIVE.md) for shorter sufficient words and [RETURN.md](RETURN.md) for a recurrence test with varying digits that succeeds on all 128 tested blocks of 512 columns.

## 1. Audit findings

The [corrected statement](OSCILLATION.md#1-results-for-the-actual-convergents) reserves index $0$ for initialization. Since $v_0=(0,1)$, the geometric sum there is $2^{b_0}-1$, divisible by 3 for even $b_0$. The prime assertions and blocks therefore start at $i,r\ge1$. No reported count or limit changes.

* **Sobolev normalization.** With the note's $1/\pi$ convention, the kernel is $e^{-|x-y|}$. Expanding the square gives exactly $1-N^{-2}\sum_{i,j}e^{-|X_i-X_j|}$. A two-point sample has dispersion $(1-e^{-|X_i-X_j|})/2$. Uniform vanishing over late pairs is equivalent to existence of a positive limit. Large blocks alone could miss sparse excursions.
* **Spacing.** Raising both residues to a common power of two kills their 2-parts. Eliminating the exponents shows that the odd parts of the orders of both 2 and 3 divide the determinant. Their least common multiple is $h_p$. Consecutive unimodular columns give the continuant bound without an extra constant.
* **Prime tail.** For the dyadic collision argument, rounding the balancing exponent contributes at most $(3/\sqrt2)\sqrt{5/(2n)}<2/3$ for $n\ge26$. The partial summation error is bounded by $(1/2+1/6)/(\ln R)^3$ using [Rosser and Schoenfeld (3.17)–(3.18)](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=7). The indicator correction uses $1/(p-1)\le2^{-n}$ directly. The bounds from the rational computations are below $0.130$ for $D_R$ and $0.0009$ for $A_R$, with $R=2^{26}$.
* **Finite results.** The published programs reproduce the output exactly. An independent calculation using interval logarithms and modular exponent tables reproduced all four rows, including the 32 certified low indices in total and the aggregate lower bound of 212 high indices. A second sieve agreed on the 3,951,267 intermediate primes and all three rounded prime sums. The high counts come from a mean inequality, so they do not locate individual high indices.

## 2. A smaller exceptional set

**Theorem.** Outside a set of Hausdorff dimension strictly less than one, both $\beta_i\le0.57$ and $\beta_i>0.70$ have positive lower natural density. This is simultaneous for all allowable choices of $b_i$.

Write $I(w)$ for the interval of slopes beginning with a finite word $w$ of positive digits. Its length is $1/(q(q+q'))$ where $q,q'$ are the final and preceding denominators. This follows by evaluating the inverse continued-fraction branch at the two endpoints. In particular $|I(w)|\le\prod_j w_j^{-2}$.

First discard slopes with $\ln m_N>12N$ infinitely often. Since $m_N\le\prod_j(1+a_j)$ for digits $a_j$, the sum of $0.9$-powers of the lengths of all bad cylinders at level $N$ is bounded by

$$
\left(e^{-6}\sum_{a\ge1}\frac{\sqrt{1+a}}{a^{1.8}}\right)^N.
$$

The base is at most $e^{-6}\sqrt{2}(1+1/0.3)<1$ by the integral test. Summing the covers over all late $N$ gives dimension at most $0.9$ for this exception.

Use the prime sums $A_K,D_K$ from [the block inequality](OSCILLATION.md#2-why-averaging-controls-undiscovered-primes) and the primitive mean $e_K$ from [the metric theorem](OSCILLATION.md#4-an-infinite-theorem-for-almost-every-slope). Choose a fixed $K\ge65536$ so large that $A_K+12D_K<0.004$. This is possible by the convergence proved in §5 of that note. Recall $e_K<0.346$. Let $Q$ be a common multiple of 11520 and the integers $p-1$ for primes $5\le p\le K$.

For a word $w$ of length $n$, start the recurrence $v_i=a_i v_{i-1}+v_{i-2}$ from any pair of columns forming an invertible matrix modulo $Q$. Call this matrix the starting frame. Read the $n$ new columns in order. Let $T_n(w)$ be the maximum, over starting frames, of the mean of $E_K$ on the new columns. Let $U_n(w)$ be 1 if **some** starting frame gives no column congruent to $(10717,5321)$ modulo 11520, and 0 otherwise. That column forces $\beta_i<0.57$.

By [Borda, equation (3)](https://arxiv.org/pdf/2303.08504#page=2), for Lebesgue-almost every slope $T_n\to e_K$ and $U_n\to0$. Indeed, an invertible change of starting frame acts on every column by the same invertible matrix and permutes the primitive columns. There are only finitely many frames, and the target modulo 11520 has positive frequency for each. Uniform primitive columns reduce to uniform primitive columns at divisor moduli by the Chinese remainder theorem.

Put $Y_n=T_n+U_n$. The variables are uniformly bounded for this fixed $K$. For any prefix $u$ the conditional probability of a following word $w$ is

$$
r_u(w)=\frac{|I(uw)|}{|I(u)|}\le 4|I(w)|.
$$

Indeed the derivative magnitude of the inverse branch for $u$ is $(q+q'x)^{-2}$ on $[0,1]$, so its maximum is at most four times its minimum. By bounded convergence the conditional means of $Y_n$ approach $e_K$ uniformly in $u$, since the conditional mean absolute deviation is at most four times the unconditional one.

Fix $n$ so large that these conditional means are all below $0.3465$. Boundedness and Taylor's formula give a fixed small $\lambda>0$ such that

$$
\sup_u\sum_{|w|=n} r_u(w)
\exp\big(\lambda(Y_n(w)-0.347)\big)<1 .
$$

This remains true with $r_u(w)$ replaced by $r_u(w)^s$ for some $s<1$. For $s\ge3/4$ the tails are uniformly dominated by a constant times $\prod_j w_j^{-3/2}$, summable at fixed $n$. On a finite set of words use uniform convergence of $x^s$ to $x$ on $[0,1]$.

Call the resulting supremum $\rho<1$. Iterate over $k$ consecutive disjoint words of length $n$. The ratios of cylinder lengths telescope. On paths with mean $Y_n$ at least $0.347$ the product of the exponential weights is at least one, so the sum of $s$-powers of the lengths of those cylinders is at most $\rho^k$. Summability and uniform shrinking of the cylinders give dimension at most $s$ for infinitely many violations.

For each remaining slope, the limsup of the mean of $Y_n$ over the disjoint words is at most $0.347$. Both $T_n$ and $U_n$ are nonnegative, so each satisfies the same bound. Thus the limsup of the mean of $E_K$ over columns is at most $0.347$, and the lower density of indices with $\beta_i\le0.57$ is at least $0.653/n$. An incomplete final word has fewer than $n$ columns. The block inequality (1) from the audited note gives $\limsup_N N^{-1}\sum_{i=1}^N X_i\le0.351$ since $\ln m_N\le12N$ eventually. Using $0.355$ as the Markov threshold gives lower density at least $1-0.351/0.355>0$ with $\beta_i>e^{-0.355}>0.70$. This proves the theorem with exceptional dimension at most $\max(0.9,s)<1$. No numerical upper bound for $s$ is claimed.

## 3. A finite word sufficient for a separation

**Explicit hypothesis.** For $L=10^7$ and $T=e^L$, assume the following uniform reciprocal estimate for coprime positive $\ell,m$,

$$
\sum_{p>T,\ p\in S_{\ell,m}}\frac1p
\le\frac4{\sqrt L}+\frac{54(1+\ln L)}{L},
$$

where $S_{\ell,m}$ consists of primes at which $3^\ell/2^m$ has power-of-two order. This is the estimate obtained by running [TOTIENT.md, Route B, §4](https://github.com/rbajaj5/Langlands-Local-Information/blob/6713b8b014b5e7bae2c804ff08354a049f2bc75d/TOTIENT.md#4-from-the-counts-to-a-positive-euler-product) with this lower cutoff. We isolate it as a hypothesis here. The finite computation does not verify the analytic inputs of Route B.

**Claim.** In any run of 1,020 consecutive regular continued-fraction digits equal to 1, the corresponding 1,020 new columns include both

$$
\beta_i\le\frac{98304}{152915}<0.643,\qquad
\beta_j>e^{-0.44117}>0.643.
$$

Consequently infinitely many such runs would imply a fixed positive separation of the liminf and limsup. No starting residue condition is needed.

**Low value.** As in the [spacing lemma](OSCILLATION.md#2-why-averaging-controls-undiscovered-primes), write $g=3^\ell 2^{-m}\bmod p$ and let $h_p$ be the odd part of the order of the subgroup generated by 2 and 3 modulo $p$. A hit means that $g$ has nontrivial power-of-two order. Every divisor $p$ of $P_i$ gives a hit. Conversely a hit with order dividing 256 forces $p\mid P_i$ for every allowed $b_i$.

The columns satisfy $v_{i+2}=v_{i+1}+v_i$ inside the run. Modulo 2 they cycle through the three nonzero vectors. Modulo 3 the four projective lines cycle in four steps. Indeed the first four coefficient columns are $(1,0),(0,1),(1,1),(1,2)$ and the fourth iterate of the step matrix is scalar modulo 3. These properties survive any invertible initial frame.

Every 12 consecutive columns therefore include one with $\ell$ odd, $m$ even and $\ell+m=0\bmod 3$. Modulo 7, $2=3^2$ and 3 has order 6. Thus $g=3^{\ell-2m}=-1$ because $\ell-2m$ is odd and divisible by 3. For $p=5,17,257$, the integer 3 is a quadratic nonresidue, so $g$ is a nonsquare. In each of the three groups $p-1$ divides 256. All four primes divide $P_i$ and their Euler factors give the stated low value.

**Frequency bound.** Write $F_0=0,F_1=1$ for the Fibonacci sequence and $z(h)=\min\{j\ge1:h\mid F_j\}$, with $z(1)=1$. It exists because the two-term recurrence is invertible on a finite set modulo $h$. Two columns $j$ steps apart have determinant of magnitude $F_j$. Hence the spacing lemma implies at most $N/z(h_p)+1$ hits in a run of length $N$. If both $2^{h_p}$ and $3^{h_p}$ equal 1 modulo $p$, the subgroup has odd order and there are no hits.

Three improvements hold without any rounding term for $N=1020$, a multiple of 60.

* At 5 the frequency is $5/6$. Here $3=2^{-1}$ modulo 5, so a hit occurs exactly when $\ell+m$ is nonzero modulo 4. The scalar Fibonacci sequence $\ell+m$ starts from a primitive pair modulo 4. It has one zero per six positions, checked on all twelve primitive pairs.
* At 7 the frequency is $1/6$. The condition is $\ell+m=0\bmod3$ and $\ell$ odd. The first condition occurs once per four positions and the second twice per three.
* At 11 a hit requires $g=-1$. In particular $m$ is odd, since 3 is a square and 2 a nonsquare modulo 11. Also $h_{11}=5$. Any two hits have index difference divisible by 5, since $F_j=0\bmod 5$ precisely for multiples of 5 (the fifth step matrix is scalar and the first four Fibonacci numbers are units). In each such residue class two of every three positions have $m$ odd. Hence frequency is at most $2/15$.

**Adding the costs.** Here $K=2^{16}$ and $R=2^{26}$. Charge the additive allowance of one hit per prime separately. Write $c_p=\ln(p/(p-1))$.

| Range | Upper bound on the mean contribution before the allowance |
|---|---:|
| $5\le p\le K$, exact ranks and the three special frequencies | 0.35787 |
| $K<p\le R$, ranks replaced by $\min(z(h_p),128)$ | 0.00336 |
| $R<p\le T$, $h_p=1$ | 0.00090 |
| $R<p\le T$, $h_p>1$ | $0.130\cdot0.482$ |
| $p>T$, all hits including any allowance | 0.00138 |

The first two rows follow by the rational computation below. In row two, if $h$ does not divide $\prod_{j=1}^{127} F_j$ the truncated rank is 128. Otherwise check individual residues, since divisibility of the product alone would be insufficient. The third row uses $A_R$. For the fourth, $h\le F_{z(h)}\le\gamma^{z(h)}$ with $\gamma=(1+\sqrt5)/2$. Thus $1/z(h)\le\ln(\gamma)/\ln h$ and we use $D_R<0.130$ and $\ln\gamma<0.482$. The last row uses the explicit hypothesis and $c_p\le1.01/p$.

Only primes through $T$ other than $2,3,5,7,11$ need the allowance. By [Rosser and Schoenfeld (3.30)](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=7), their total cost is at most

$$
\ln\left(2L\cdot\frac{16}{77}\right)<15.3,
$$

since the product of $p/(p-1)$ over the five excluded primes is $77/16$. Divide by 1020 and add the five rows to obtain $\overline X<0.44117$. At least one $X_j$ is below this bound. This proves the claim.

### Two variants with weaker inputs

In both variants, trim at most 59 digits from the end of each run so the length is divisible by 60. This keeps the three special frequency bounds exact.

1. **Qualitative uniformity only.** If the reciprocal tail tends to zero uniformly in coprime columns, arbitrarily long runs of ones suffice. Fix a cutoff $T>R$, take lengths to infinity so the allowance through $T$ vanishes, then let $T$ increase. The resulting upper mean is at most $0.42479$.
2. **No uniformity input.** The same argument works for runs of length $N\to\infty$ with $\ln\ln m_{\mathrm{last}}=o(N)$. Use $T=m_{\mathrm{last}}^4$ and the $3/m_{\mathrm{last}}$ bound in the audited note, with first occurrences costing $O(\ln\ln m_{\mathrm{last}})$ in total.

These are sufficient conditions. Failure to find such a word says nothing decisive about convergence. For $\log_3 2$ the longest runs in the certified digits 1 through 12512 have length eight, beginning at indices 4963 and 6647. No infinite recurrence of the required kind has been proved here.

## 4. Check the computations

From the repository root, run these checks with Python 3.10 or later and assertions enabled. Each comparison should produce no differences.

~~~sh
(python order_tail.py && python oscillation.py) | diff -u oscillation-results.txt -
python fibonacci_runs.py | diff -u recurrence-results.txt -
~~~

[fibonacci_runs.py](fibonacci_runs.py) imports the sieve, logarithm weights and certified digit generator from [order_tail.py](order_tail.py) and [oscillation.py](oscillation.py). It tests the small periods and numerical margins, and rounds the first two rows of the table up term by term in units of $10^{-12}$. The two sums in those units are $357869230318$ and $3357197954$. These mathematical arguments were developed with AI assistance and are provided for review. The programs do not prove infinite recurrence or the Hausdorff-dimension claim.
