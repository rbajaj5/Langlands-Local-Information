# The correlation curve at the critical noise scale

Start with fair, independent switches in a labelled rational Collatz cycle. Keep a word when it gives the prescribed denominator. Redraw each switch independently with probability $\epsilon=c/s$, where $s$ is the number of switches. How correlated are the original and new decisions?

**Answer.** Up to an error tending to zero, the curve is a weighted sum of exponentials computable from the primes of the sieve modulus $T=P_b$. A single redraw can leave a bit unchanged. The limiting mean number of actual changes is $c/2$. The probability of no changes tends to $e^{-c/2}$. A nonempty set of changes can still leave the two decisions correlated. The [uniform totient bound](TOTIENT.md) shows that the full sequence of convergents has multiple limiting curves.

[When does one curve exist?](CONVERGENCE.md) · [Reproduce the calculations](critical_profile.py) · [Output](critical-results.txt) · [Initial slope and DTC](POISSON.md)

## 1. Formula for every subsequential limit

Write $f=1_{\{\gcd(Z,T)=1\}}$, where $Z=z_0+\sum_j w_j\eta_j$. The correlation is taken under the fair proposal law, **before** filtering. Set

$$
C_s(\epsilon)=\mathrm{Corr}(f(\eta),f(\eta^{(\epsilon)})),\qquad
\beta_m=\frac{\varphi(T)}{T}.
$$

We use all eligible switches except the reserved markers in the [critical construction](https://github.com/plasma-ai/collatz/blob/71b53079bf1e9524b1e8b6272414136e5109a76c/wiki/research/models_computation/tao_power_rate/critical_cycle_counts.md#L282-L309), with fixed eligibility width. The arithmetic input is the [two-residue sieve in §5 of the scalar proof](https://github.com/rbajaj5/collatz-conditional-information/blob/3e839e3e5435898a1f585f49c2a18f327eefff8c/PROOF.md#5-local-sieve-with-prescribed-residues). This refines the [order of the threshold](https://github.com/rbajaj5/collatz-conditional-information/blob/3e839e3e5435898a1f585f49c2a18f327eefff8c/noise-threshold.md).

For squarefree $q>1$ coprime to six, take $U_q=(\mathbb Z/q\mathbb Z)^\times$ and $H_q=\langle 2,3,-1\rangle\subseteq U_q$. Define

$$
\lambda_q(a)=\frac{1}{|H_q|}\sum_{h\in H_q}\sin^2(\pi ah/q),\qquad
A_q(c)=\frac1{\varphi(q)}\sum_{a\in U_q}e^{-c\lambda_q(a)}.
$$

A rate depends only on the coset $aH_q$. In particular, one may average over cosets with equal weights. Define a finite arithmetic prediction

$$
\Phi_m(c)=\frac{\beta_m}{1-\beta_m}
\sum_{q\mid\mathrm{rad}(T),\,q>1}\frac{A_q(c)}{\varphi(q)}.
$$

**Theorem.** For every fixed $C<\infty$,

$$
\sup_{0\le c\le C}|C_s(c/s)-\Phi_m(c)|\longrightarrow 0.
$$

Pass to a subsequence on which $\beta_m\to B$ and each fixed prime eventually always divides $T$ or eventually never does. Such a further subsequence exists in every subsequence by compactness and diagonal extraction. Let $\mathcal P$ be the primes eventually present, and $\mathcal D$ the squarefree products of one or more primes from $\mathcal P$. Put $v_q=B/((1-B)\varphi(q))$. On this subsequence the limit is

$$
\boxed{\displaystyle
F(c)=\left(1-\sum_{q\in\mathcal D}v_q\right)e^{-c/2}
+\sum_{q\in\mathcal D}v_q A_q(c).}
$$

Both sums are absolutely convergent. The first coefficient is the probability mass that goes to arbitrarily large moduli. For the actual family, the [uniform reciprocal tail](TOTIENT.md#5-what-changes-in-the-correlation-theorem) gives $B=\prod_{p\in\mathcal P}(1-1/p)>0$ and $\sum_{q\in\mathcal D}v_q=1$. Thus the first coefficient is zero. We retain the general formula to separate the probabilistic derivation from that analytic input.

**Does one limit work for the entire sequence?** No. For consecutive convergents with both signs included, [the companion proof](CONVERGENCE.md) shows that a common limit would require $\beta_m\to0$. This contradicts the [totient estimate](TOTIENT.md). For either sign alone, curve convergence reduces to eventual stabilization of every fixed prime's membership.

## 2. Poissonization and the divisor weights

The precise family uses reduced convergents $\ell/m$ to $\theta=\log_3 2$ and a power of two $b\asymp(\ln m)^2/\sqrt{\ln\ln m}$. Set $X=3^\ell$, $Y=2^m$ and $T=(X^b-Y^b)/(X-Y)$. All prime factors are at least five. Eventually $5\mid T$ or $17\mid T$ by [the scalar argument](https://github.com/rbajaj5/collatz-conditional-information/blob/3e839e3e5435898a1f585f49c2a18f327eefff8c/PROOF.md#the-arithmetic-lower-bound), so $1-\beta_m\ge 1/17$. The slopes $w_j=L2^{a_j}3^{d_j}$ are units modulo $T$.

In the [rate-one redraw process](POISSON.md), run to time $-s\ln(1-c/s)$ for $c<s$. This gives exactly the requested law. At time $c$ itself the per-bit redraw probability is $1-e^{-c/s}$. The two correlations differ by at most $c^2/(2s)$, since the Walsh expansion is a convex combination of $(1-\epsilon)^k$ with $1\le k\le s$. This argument works even when acceptance is rare.

A redraw at probability $c/s$ produces a set $J$ of independent **flips** with inclusion probability $c/(2s)$, independent of the original word. For fixed $J$ the shift is

$$
\Delta=\sum_{j\in J} w_j(1-2\eta_j).
$$

For any fixed bound on $|J|$, its complement contains an untouched interval of length proportional to $s\asymp m$. Freeze the exterior of such an interval. Simultaneous acceptance of $Z$ and $Z+\Delta$ forbids one residue at $p\mid\Delta$ and two otherwise, for each $p\mid T$. The uniform sieve gives joint probability

$$
(1+o(1))\beta_m\prod_{p\mid T}R_p(\Delta),\qquad
R_p(x)=\frac{p-2+1_{\{p\mid x\}}}{p-1}.
$$

Average over the exterior. Both marginal acceptance probabilities are $\mu=(1+o(1))\beta_m$. Subtract $\mu^2$ and divide by $\mu(1-\mu)$. Thus the fixed-set correlation is

$$
\frac{\mathbb E\prod_{p\mid T}R_p(\Delta)-\beta_m}{1-\beta_m}+o(1).
$$

The **relative** sieve error is important here. Both the exact correlation and the displayed main term are uniformly bounded. The tail of $|J|$ above $k$ costs at most $C/(2k)$ in probability for $c\le C$. First let $m$ grow at fixed $k$, then let $k$ grow. Hence the same formula holds averaged over all flip sets, uniformly on bounded $c$ intervals.

Write $e(x)=\exp(2\pi i x)$. The key local identity is

$$
R_p(x)=1-\frac1p+\frac1{p(p-1)}\sum_{u=1}^{p-1}e(ux/p).
$$

Independently activate each prime with probability $1/p$. Choose a uniform nonzero numerator for each active prime. By the Chinese remainder theorem the sum of these fractions modulo one is $a/q$, where $q$ is the product of active primes and, conditional on any given product $q>1$, $a$ is uniform in $U_q$. The empty choice has probability $\beta_m$, exactly the subtracted term. After removing it the weights are

$$
\Pr(Q=q\mid Q>1)=\frac{\beta_m}{(1-\beta_m)\varphi(q)}.
$$

Averaging the character over the independent signs and flips now gives

$$
\mathbb E e(a\Delta/q)
=\prod_{j=1}^s\left(1-\frac cs\sin^2(\pi a w_j/q)\right)
=e^{-c L_{m,q}(a)}+O_C(1/s),
$$

where

$$
L_{m,q}(a)=\frac1s\sum_j\sin^2(\pi a w_j/q).
$$

The error follows by expanding the logarithm uniformly for $s>2C$. Equivalently, Poissonize the number of flips to mean $c/2$ and choose coordinates with replacement. An independently signed step has characteristic function $1-2L_{m,q}(a)$, so the Poisson generating function gives precisely the displayed exponential. This proves the empirical-rate formula even before using the special positions of the switches.

## 3. Fixed moduli see the actual switch positions

For fixed $q$ divide out the common multiplier $L$. It only permutes the unit frequencies. Put $\alpha=\ell/m$. The eligible heights satisfy $0<\lceil\alpha i\rceil-\alpha i<\gamma$ at a fixed $0<\gamma<1-\theta$. At such a height the baseline pair is $01$, starting at $i-1$. The number of ones after the pair is $\ell-\lceil\alpha i\rceil-1$. Thus the exponent pair is

$$
(a_j,d_j)=(i-1,\ell-\lceil\alpha i\rceil-1).
$$

The [reserved entries](https://github.com/plasma-ai/collatz/blob/71b53079bf1e9524b1e8b6272414136e5109a76c/wiki/research/models_computation/tao_power_rate/critical_cycle_counts.md#L336-L376) use all these exchanges except $o(m)$ spaced markers.

Let $N$ be a common multiple of the orders of 2 and 3 modulo $q$. Along $i=h+Nk$, the fractional parts of $\alpha i/N$ are equidistributed in the limit. Indeed the geometric sum at each fixed nonzero frequency $r$ has denominator $1-e(r\alpha)$ tending to a nonzero number, since $\theta$ is irrational. Dividing by the number of terms gives zero, so the interval criterion for equidistribution applies. For each residue $u$ modulo $N$, eligibility with $\lceil\alpha i\rceil\equiv u\bmod N$ picks the arc $((u-\gamma)/N,u/N)$ modulo one.

Consequently each exponent pair modulo $N$ has limiting frequency $1/N^2$ among switches, unaffected by the marker deletions. The map $(a,d)\mapsto 2^a3^d$ has equal fibers on its image. Averaging $\sin^2$ also allows adjoining $-1$. This proves $L_{m,q}(a)\to\lambda_q(a)$ after relabelling the unit frequency, for each fixed $q$ along indices where $q$ occurs. Arbitrary thinning of the eligible positions would require its own argument.

## 4. Large moduli contribute one rate

The preceding equidistribution was only for **fixed** $q$. Here is the uniform estimate that allows $T$ to grow. Let $P$ be the largest prime of squarefree $q$ and $K$ an upper bound on both successive exponent gaps. For $a$ uniform on $U_q$ put

$$
V(a)=\frac1s\sum_j e(a w_j/q),\qquad
L_{m,q}(a)=\frac{1-\mathrm{Re}V(a)}2.
$$

If $i<j$ and $w_i\equiv w_j\bmod P$, then $P$ divides the nonzero integer $2^{a_j-a_i}-3^{d_i-d_j}$, of absolute value below $3^{K(j-i)}$. Each residue occurs at most $1+sK\ln 3/\ln P$ times. For a nonmatching pair, averaging its character over the $P$ component of the uniform unit frequency gives a factor $-1/(P-1)$, with all other factors bounded in modulus by one. Expanding the square therefore gives

$$
\mathbb E_a |V(a)|^2
\le \frac1s+\frac{K\ln 3}{\ln P}+\frac1{P-1}.
$$

By Cauchy–Schwarz and the $c$-Lipschitz bound on $x\mapsto e^{-cx}$ over $[0,1]$, the average exponential differs from $e^{-c/2}$ by at most $c/2$ times the square root of this bound.

For the ideal subgroup average the same estimate holds without $1/s$ and with $K\ln 3$ replaced by $\ln 2$. Indeed the projection of $H_q$ modulo $P$ is uniform on a group containing the powers of 2, whose order is at least $\ln(P+1)/\ln 2$. The chance of a matching pair of independent group elements modulo $P$ is at most the reciprocal of this order.

Split at $P\le R$. Only finitely many squarefree $q$ occur below this cutoff, so §3 applies there. Above it, replace both averages by $e^{-c/2}$ with the bounds just proved. The weights sum to one. Taking $m$ and then $R$ to infinity proves the theorem. The same split proves the subsequence formula, since the mass of each fixed $q$ converges and every finite sum of limiting weights is at most one. In particular the limiting curve tends to zero as $c\to\infty$ because every rate is positive.

## 5. Check against the DTC identity

Does the curve have the right initial slope? Write $G_m(c)=C_s(c/s)$. The derivative at zero agrees exactly with the derivative for the rate-one redraw clock because $1-e^{-c/s}$ and $c/s$ have the same derivative there. By the [Poissonized DTC identity](POISSON.md), with $Y_{\mathrm{acc}}$ the uniform accepted word,

$$
-G_m'(0)=\frac{\mathrm{DTC}(Y_{\mathrm{acc}})-\log_2\mu}{2s(1-\mu)}
=\frac{1-\prod_{p\mid T}\frac{p-2}{p-1}}{2(1-\beta_m)}+o(1).
$$

The second equality uses [the single-switch estimate](https://github.com/rbajaj5/collatz-conditional-information/blob/3e839e3e5435898a1f585f49c2a18f327eefff8c/PROOF.md#4-what-changes-at-single-switch-resolution). The same main term is exactly $-\Phi_m'(0)$. To check this directly, average $1-2\lambda_q(a)$ over the units. The result is $(-1)^{\omega(q)}/\varphi(q)$, where $\omega(q)$ counts prime divisors, by the [unit sum calculation](CONVERGENCE.md). Including the empty product for a moment gives

$$
\beta_m\sum_{q\mid\mathrm{rad}(T)}
\frac{(-1)^{\omega(q)}}{\varphi(q)^2}
=\beta_m\prod_{p\mid T}\left(1-\frac1{(p-1)^2}\right)
=\prod_{p\mid T}\frac{p-2}{p-1}.
$$

Removing $q=1$ and normalizing gives the claimed slope. This checks the derivative separately from convergence of the function values.

## 6. Examples and tests

For a controlled calculation with just primes 5 and 17, $H_q=U_q$ for $q=5,17,85$ (the generated groups have sizes 4, 16 and 64). Here $\beta=64/85$. Averaging the cosines over units gives $-1/4,-1/16,1/64$, respectively. The profile is

$$
F_{\{5,17\}}(c)=
\frac{16e^{-5c/8}+4e^{-17c/32}+e^{-63c/128}}{21}.
$$

This illustrates the formula. No claim is made that only those primes survive on a subsequence of the Collatz family. For the two finite fixtures, the exact Boolean correlations are as follows, rounded to six places.

| Switches | $c=1$ | $c=2$ | $c=4$ |
|---:|---:|---:|---:|
| 8 | 0.576493 | 0.323020 | 0.091144 |
| 15 | 0.544002 | 0.288123 | 0.074233 |

These differ from the clock values at $t=c$ in [the earlier note](POISSON.md). The fixtures use small periods to test the algebra. They are not evidence of distinct subsequential limits.

Run with Python 3.10 or later and the standard library.

~~~sh
python critical_profile.py
~~~

[The verifier](critical_profile.py) compares rational Walsh sums with the direct transition matrices. It checks five fixed moduli against a separate Poisson random walk, starting uniformly on units and adding a uniform element of $H_q$ at each jump of a clock of rate $1/2$. It also verifies the [eight-prime certificate](CONVERGENCE.md) by integer modular arithmetic.

The last four rows of [the output](critical-results.txt) estimate $\Phi_m$ for actual convergents, labelled $(m,\ell,b)$. They include squarefree divisors up to 20,000 and test primes up to $D=3{,}000{,}000$. For $p\ge5$, membership in $T$ is equivalent to $X\ne Y$ and $X^b=Y^b$ modulo $p$, since $p\nmid b$. As $T<2^{b\max(2\ell,m)}$, at most $J=\lfloor b\max(2\ell,m)/\lfloor\log_2 D\rfloor\rfloor$ prime factors exceed $D$. The known totient product times $1-J/D$ lower bounds $\beta_m$. Substituting that lower bound gives lower weights. The missing mass is one minus their sum and bounds the additive truncation error since all exponentials lie in $[0,1]$. Values of exponentials use floating point. **The mass bound covers truncation of the arithmetic prediction only.** We supply no finite error bound for the sieve or the passage from empirical to subgroup rates.

This AI-assisted argument concerns labelled rational-cycle switches. It makes no assertion about integer Collatz trajectories or global Langlands reciprocity.
