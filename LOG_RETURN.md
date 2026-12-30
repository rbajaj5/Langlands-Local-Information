# Can the tail at position 5 return after a 1?

**The infinite assertion for $\log_3 2$ remains open here.** We give a test involving just integer rounding and the ratio of two fixed logarithms, a bound on overlapping copies for this specific number, and a finite certificate covering every denominator in an explicit range. [One changed digit](MARKER.md) shows why even simultaneous modular recurrence with an exact predecessor 1 cannot by itself prove exact recurrence. The [largest-gap test](THREE_GAPS.md) gives another route via normalized powers of two.

## 1. Which number has to return?

Write $\theta=\log_3 2=[0;1,1,1,2,a_5,\ldots]$ and set

$$
x=\frac{\ln(9/8)}{\ln(32/27)}
 =\frac{2-3\theta}{5\theta-3}
 =[0;1,a_5,a_6,\ldots]=[0;b_1,b_2,\ldots].
$$

This follows from [CUSPS §2](CUSPS.md) by subtracting 1. In particular $0.69<x<0.70$. The two rational bases are multiplicatively independent since their exponent columns at 2 and 3 have determinant $-1$. Thus $x$ is irrational, and [Gelfond–Schneider](https://mathworld.wolfram.com/GelfondsTheorem.html) rules out algebraic irrationality.

Let $T(z)=1/z-\lfloor1/z\rfloor$. A copy of $L$ digits starting at $a_j$ after a 1, $j>5$, means precisely that $x$ and $T^k x$ share $L+1$ initial digits, where $k=j-5$. The first shared digit is the predecessor. Thus the question is whether

$$
\liminf_{k\to\infty}|T^k x-x|=0. \tag{R}
$$

The continued-fraction cylinders shrink to $x$, which lies in their interiors. Bounded shifts cannot match unbounded lengths because that would make $x$ periodic. By [PREFIX](PREFIX.md), (R) would force the $(3,5)$ ray at **every** depth. The converse fails even when all four rays recur.

## 2. An arithmetic test over all integers

For an integer $q\ge2$ choose a sign $\sigma$. Use $p=\lfloor qx\rfloor$ for $+1$ and $p=\lceil qx\rceil$ for $-1$. Skip pairs with $\gcd(p,q)>1$. Let $c$ be the unique integer in $1,\ldots,q-1$ with $cp\equiv-\sigma\pmod q$. Define

$$
E_\sigma(q)=(q+cx)\,\sigma(qx-p)-x.
$$

**Theorem.** Condition (R) is equivalent to $\liminf_{q\to\infty}|E_+(q)|=0$, with the liminf over admitted denominators. It is also equivalent to the same condition allowing either sign. No distribution hypothesis is used.

**Why a small value certifies a convergent.** Put $a=(cp+\sigma)/q$ and $g(t)=(at+p)/(ct+q)$. Its matrix has determinant $\sigma$. Whenever $|E_\sigma(q)|<1/10$, elementary rearrangement gives

$$
t=\frac{x+E_\sigma(q)}{1-(c/q)E_\sigma(q)}\in(0,1),
\qquad x=g(t).
$$

Indeed $t$ is between $0.59/1.1$ and $0.8/0.9$. Here $0<p<q$ by the rounding rule and coprimality. Of the two finite expansions of $p/q$, choose the one with determinant $\sigma$ in the order (previous, current). Their signs differ because splitting the last digit increases the length by one. The previous denominator must be $c$ by its defining congruence and range. Thus $a/c$ is that predecessor. Appending the irrational complete quotient $1/t>1$ proves that $p/q$ is an ordinary convergent of $x$ at some index $k$, with $t=T^k x$.

**Conversely**, for every convergent $p_k/q_k$ with $k\ge2$ the prescribed rounding and coprimality hold, with $\sigma=(-1)^k$ and $c=q_{k-1}$. The determinant gives

$$
q_k x-p_k=\frac{\sigma T^k x}{q_k+q_{k-1}T^k x},
\qquad
E_\sigma(q_k)=\frac{T^k x-x}{1+(q_{k-1}/q_k)T^k x}. \tag{1}
$$

In particular the absolute error is between half the return distance and the whole distance. These two directions prove the equivalence with both signs.

**Why the lower rounding suffices.** Given (R), start a chain of nested prefix lengths at any desired length $h$. Each next prefix ends at a later occurrence of the previous prefix, so every shorter member is also a suffix of every longer member. Two lengths of the same parity can be chosen with arbitrarily large difference $k$. Then $k$ is even and the digit string at shift $k$ matches at least $h$ digits. Let $h$ grow. This proves the plus-sign version. More strongly, for any fixed $m$ one may impose

$$
p\equiv c\equiv0,\qquad q\equiv1\pmod m
$$

in the plus-sign test. Choose the two lengths to agree both in parity and in their prefix matrix modulo $m$. Cancellation as in [PREFIX §2](PREFIX.md) gives the identity matrix at the difference.

**What is missing arithmetically?** Already on the plus side one needs $q\{qx\}$ to approach $x/(1+x c/q)$ along a subsequence, with $c$ tied to the same numerator. Equidistribution of $\{qx\}$ in fixed intervals gives no such conclusion. Even unusually small $q\{qx\}$ alone would miss this moving target, which stays above $x/(1+x)$.

## 3. A bound on repetitions for the actual logarithm

**Theorem.** If $b_{k+i}=b_i$ for $1\le i\le r$ at a positive shift $k$, then

$$
1+\lfloor r/k\rfloor<2^{80},\qquad r<2^{80} k.
$$

In particular the initial word cannot start with arbitrarily high powers of shorter words. The constant is enormous. The assertion constrains overlaps and permits arbitrarily long copies at sparse positions.

**Proof.** The first two shifts give $r=0$ since $b$ starts $1,2,3$. For $k\ge3$ put $q=q_k\ge10$ and let $z=[0;\overline{b_1,\ldots,b_k}]$. Its fixed point equation is

$$
q_{k-1}z^2+(q_k-p_{k-1})z-p_k=0.
$$

The infinite periodic expansion is irrational, so this equation gives a quadratic irrational whose primitive minimal polynomial has maximum coefficient at most $q$. The nonzero linear form

$$
\Lambda=\ln(9/8)-z\ln(32/27)
$$

has algebraic coefficients. Apply [Philippon and Waldschmidt, *Lower bounds for linear forms in logarithms*, Theorem 1.1, pp. 280–281](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/Durham1986PW.pdf#page=1). In their notation $n=D=2$, $\beta_0=0,\beta_1=1,\beta_2=-z$, $A_1=9$, $A_2=A=32$, $B\le q$. These $A_j$ dominate the naive heights, $e^2$ and the exponentials of the absolute logarithms. Their bound $|\Lambda|\ge e^{-U}$ gives

$$
U\le 2^{77}\ln 9\,\ln 32\,\ln(q\ln 32)<2^{81}\ln q,
$$

since $\ln 9\,\ln 32<8$ and $\ln 32<q$. Hence $|x-z|>q^{-2^{81}}$ as $0<\ln(32/27)<1$.

On the other hand the copy forces the initial $k+r$ digits to be periodic with period $k$, even when the matched strings overlap. Thus $x,z$ lie in the same cylinder of length less than $q_{k+r}^{-2}$. Concatenating words multiplies their continuants up to an additional nonnegative term, by multiplying their nonnegative digit matrices. There are $1+\lfloor r/k\rfloor$ full copies in that prefix. Consequently

$$
q^{1+\lfloor r/k\rfloor}\le q_{k+r}<q^{2^{80}},
$$

as claimed.

**Spacing consequence.** Any two occurrences of the first $h$ digits of $b$ have starting positions separated by more than $h/2^{80}$. Indeed for a gap $k<h$ their overlap gives $r=h-k$ in the theorem, so $\lfloor h/k\rfloor<2^{80}$. This controls the multiplicity of matches in a window, with no positive lower bound on their number. It also gives an effective period bound for [the largest-gap formula](THREE_GAPS.md).

## 4. Finite certificates for the logarithm

The [integer enclosure](DIGITS.md) now reaches $N=2^{26}=67{,}108{,}864$ positive digits of $\theta$. The final denominator has 114,890,890 bits. The [streaming scan](tail_scan.c) starts a candidate at the digit after every 1 from position 5 onward. It checks overlapping copies and counts a match up to the end of input. It stops with failure if any match exceeds its capacity of 64.

| Copied digits, excluding the preceding 1 | Positions with at least that many | First starting position |
|---:|---:|---:|
| 1 | 4,725,808 | 73 |
| 2 | 439,554 | 344 |
| 3 | 191,910 | 344 |
| 4 | 8,684 | 35,058 |
| 5 | 1,490 | 35,058 |
| 6 | 1 | 9,701,242 |
| 7 | 0 | — |

The [one six-digit match](tail-results.txt) is $2,3,1,5,2,23$. Its next digit is 10, whereas $a_{11}=2$. It occurs at an odd shift. The scan adds no evidence beyond a finite cutoff.

**An exhaustive denominator interval.** Put $K=N-3-64=67{,}108{,}797$ and let $q_K$ refer to $x$. The [arithmetic certificate](tail-error-results.txt) bounds the minima over **all admitted denominators** $2\le q\le q_K$. The two integer endpoints in each row enclose $10^{17}$ times the minimum.

| Sign | Minimizing shift $k$ | Lower endpoint | Upper endpoint |
|---|---:|---:|---:|
| $+$ | 22,495,632 | 2,706,533,140 | 2,706,533,141 |
| $-$ | 9,701,237 | 1,788,723,484 | 1,788,723,485 |

Here $q_K\ge2^{114{,}508{,}095}$. The [Python verifier](tail_error.py) partitions the $K$ digits into blocks of length 128 and a final remainder, sums the floors of the base-two logarithms of their continuants, and uses supermultiplicativity. It does not loop over numbers up to $q_K$.

Section 2 reduces every value below $1/10$ to a shift $2\le k\le K$ of the appropriate parity, since denominators increase strictly from index 1. Outside the cylinder $[0;1,2,3,1,5,\ldots]$, (1) bounds the error below by half the distance of $x$ to its nearer endpoint. For the other shifts the verifier encloses $x,T^k x$ and $[0;b_k,\ldots,b_1]=q_{k-1}/q_k$ with rational endpoints using 64 digits in each direction, or all available digits for a shorter backward fraction. It checks that each winning upper bound is strictly below every competing lower bound, including the two exclusions above.

The [small tests](test_tail_error.py) compare this method to both rounding rules on all $q$ through 50,000, including examples with small errors of both signs. None of the finite minima rules out smaller errors later.

## 5. Reproduction

Use Python 3.10+, a C17 compiler and GMP. The optional OpenMP flag is described in [DIGITS](DIGITS.md).

~~~sh
set -e
python -m unittest -v test_tail_scan test_tail_error test_three_gaps
cc -O3 -std=c17 -fopenmp certified_cf.c -lgmp -o certified_cf
./certified_cf 67108864 > digits.txt
sha256sum digits.txt
cc -O3 -std=c17 tail_scan.c -o tail_scan
./tail_scan < digits.txt > matches.txt
diff -u tail-results.txt matches.txt
python tail_error.py < digits.txt > errors.txt
diff -u tail-error-results.txt errors.txt
~~~

The expected SHA-256 of the space-separated digits with final newline is

~~~text
24b8a2651114126a386d5ed26f94238fa2aabeb3ef6f01dc75419108959053b6
~~~

For the direct four-ray test on the same digits see [THRESHOLD](THRESHOLD.md).
