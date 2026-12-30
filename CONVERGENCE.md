# Can the arithmetic mixture converge to one curve?

This note continues [the critical profile theorem](CRITICAL.md). Throughout, convergence of curves means convergence for every fixed $c\ge0$. The proof also gives uniform convergence on each bounded interval. A single value of $c$ need not identify a profile.

## 1. Criterion on any selected sequence

**Update.** The [uniform totient bound](TOTIENT.md) excludes case 1 below and makes the density in case 2 automatic once the prime memberships stabilize. Thus there is **no common limit along all consecutive convergents**. We give the original criterion first because it uses no zero-free theorem.

Let $T_m=P_b$ and $\beta_m=\varphi(T_m)/T_m$ as in the theorem. A limit exists exactly in the following two cases.

1. $\beta_m\to0$. The curve is $e^{-c/2}$.
2. $\beta_m\to B>0$ and for every fixed prime $p$, the truth value of $p\mid T_m$ is eventually constant. The curve is the stated mixture for $B$ and the persistent prime set $\mathcal P$.

This applies, in particular, when selecting just one sign of the approximation. **For the sequence of all consecutive convergents, only case 1 is possible if a limit exists.** Section 3 proves this additional assertion. The new estimate gives $\beta_m>1/1000$ for every convergent with positive numerator.

### Why the curve remembers the primes

Sufficiency follows from the [profile formula](CRITICAL.md). For case 1 one may pass to a further subsequence stabilizing all fixed primes, since every such extraction gives the same answer.

For necessity, extract subsequences on which the data stabilize as in that formula. Every curve is the Laplace transform of a probability measure on $[0,1]$ consisting of atoms at the rates $\lambda_q(a)$ and possibly $1/2$. The curve determines the measure. Derivatives at zero give all moments, and polynomials approximate continuous functions on this interval.

The apparent problem is that distinct $q$ could give exactly the same rate. To group atoms without ambiguity, attach to a rate $x$ the mean of all algebraic conjugates of $1-2x$ over the rationals. Call it $\tau(x)$. This depends only on $x$. For the contribution from squarefree $q>1$ it is

$$
\tau(\lambda_q(a))=\frac{\mu_{\mathrm{Mob}}(q)}{\varphi(q)},
$$

where $\mu_{\mathrm{Mob}}(q)=(-1)^{\omega(q)}$ and $\omega(q)$ counts prime factors. Indeed $1-2\lambda_q(a)$ is the average of $\cos(2\pi ah/q)$ over $h\in H_q$. The [cyclotomic automorphisms](https://math.stanford.edu/~conrad/121Page/handouts/cyclotomic.pdf) multiply the exponent by every unit modulo $q$. Averaging these automorphisms counts all distinct conjugates with equal multiplicity. For each $h$ the unit sum of the exponentials factors by the Chinese remainder theorem into a product of $-1$ over the primes of $q$. Divide by $\varphi(q)$ and take real parts. This is the elementary squarefree case of the Ramanujan sum.

In particular every finite $q$ gives a nonzero label, while $\tau(1/2)=0$. When $B>0$, at least one of 5 or 17 persists by the arithmetic lower bound. Its contribution has positive mass. Thus the curve distinguishes $B=0$ from $B>0$.

For $B>0$ let $N_n$ count products $q\in\mathcal D$ with $\varphi(q)=n$. The mass at rates with $|\tau(x)|=1/n$ is

$$
M_n=\frac{B}{1-B}\frac{N_n}{n}.
$$

Only primes at most $n+1$ can occur in these products. The smallest $n$ of positive mass comes from the smallest persistent prime alone, so $N_n=1$ there. This recovers $B$ from $nM_n=B/(1-B)$. Now every $N_n$ is known. For each prime $p\ge5$ in increasing order, subtract from $N_{p-1}$ the contributions from products of smaller persistent primes. A composite product containing $p$ has totient strictly larger than $p-1$. The remainder is exactly the indicator of membership of $p$ in $\mathcal P$.

Consequently if all subsequential curves agree, either every cluster value of $\beta_m$ is zero, or they have the same positive $B$ and identical stable prime sets. A prime that kept changing membership would give two extractions disagreeing on it. This proves the criterion.

## 2. A positive-density limit really is a mixture

Eventually at least two of $5,17,257$ divide $T_m$. For these primes, once $256\mid b$, the only obstruction to membership is $3^\ell=2^m$ modulo the prime. The respective orders of $(3,2)$ modulo 17 and 257 are $(16,8)$ and $(256,16)$, verified by successive squaring. For odd $\ell$, both 17 and 257 therefore occur. For even $\ell$, $m$ is odd, so 5 occurs. Missing 17 then forces $v_2(\ell)=1$ by equality of the orders of $3^\ell$ and $2^m$. Missing 257 would require $v_2(\ell)=4$, which cannot hold simultaneously.

On an extracted limit with $B>0$, at least two such primes persist. Each has $H_p=U_p$ since 3 generates the group, and gives positive mass at $p/(2(p-1))$. These rates are distinct. The limiting measure is therefore never a point mass when $B>0$.

## 3. Eight primes rule out stabilization across both signs

Let $(\ell_n,m_n)$ range over **all** consecutive reduced continued-fraction convergents. Neighbors have determinant $\pm1$. Thus infinitely many numerators are odd, and consecutive pairs never lie on the same line modulo 7.

For each of the eight projective slopes modulo 7 take $p=7\cdot2^k+1$ from the table. A finite slope $r$ means $\ell\equiv rm\bmod 7$. The last column means $m\equiv0\bmod 7$.

| Slope | 0 | 1 | 2 | 3 | 4 | 5 | 6 | $\infty$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $k$ | 14 | 20 | 6 | 52 | 26 | 4 | 390 | 50 |

The function `verify_cover()` in [critical_profile.py](critical_profile.py) checks the following congruences modulo each candidate $p$ by repeated squaring.

$$
3^{(p-1)/2}\equiv-1,\qquad 2^{(p-1)/2}\equiv1.
$$

The first congruence certifies primality. Every prime factor $d$ of $p$ forces $2^k$ to divide the order of 3 modulo $d$, hence $d\ge 2^k+1>\sqrt p$. A composite $p$ would have a smaller prime factor.

Set $A=3^{2^k}$ and $D=2^{2^k}$ modulo $p$. Both are seventh roots of unity. For a finite slope the check gives $A\ne1$ and $A^r=D$. For the last column $A=1$ and $D\ne1$. Thus $A^\ell=D^m$ exactly on the indicated line.

For odd $\ell$, $3^\ell/2^m$ is a nonsquare by the half-power tests, hence different from one. On its indicated line the ratio has order dividing $2^k$, so this column's prime divides $P_b$ as soon as $2^k\mid b$. Conversely, for any numerator, membership requires the indicated line because $b$ is a power of two and $p-1=7\cdot2^k$. The prime from an odd numerator therefore **cannot** occur at the next convergent.

Eventually $2^{390}\mid b$ since $b$ is an unbounded power of two tending to infinity. Infinitely many odd numerators and only eight columns force at least one fixed prime to occur and disappear infinitely often. This rules out case 2 for the combined sequence. The argument is asymptotic. The large exponent in the certificate is not a practical cutoff for numerical experiments. Skipping every other convergent removes the adjacent-determinant argument.

## 4. A sufficient condition for more than one limit point

This alternative sufficient condition uses only the elementary arithmetic argument below and the earlier profile theorem. The [uniform totient proof](TOTIENT.md) avoids the growth condition entirely by using stronger analytic inputs. If the full sequence satisfies

$$
\liminf_{N\to\infty}\frac{\ln m_N}{N}<\infty,
$$

then $\beta_{m_i}$ cannot tend to zero. By §3 there are then at least two different subsequential curves. We do **not** assume this growth condition is known for $\log_3 2$.

To see this, write $h_p$ for the odd part of the order of 2 modulo $p\ge5$. Apart from a set of primes with finite sum of reciprocals, $h_p\ge p^{1/4}$. Indeed, in $[x,2x)$ there are $O(x^{7/8})$ integers congruent to 1 modulo $2^{\lceil(\log_2 x)/8\rceil}$. For any other prime there with $h_p<p^{1/4}$, the order of 2 is at most $2x^{3/8}$, since its power of two part divides $p-1$. All such primes divide

$$
\prod_{1\le j\le 2x^{3/8}}(2^j-1),
$$

whose logarithm is $O(x^{3/4})$. Summing the two count bounds divided by $x$ over dyadic $x$ proves the assertion.

If $p$ divides both $T_{m_i}$ and $T_{m_j}$ with $i<j$, then modulo $p$ the ratios $3^{\ell_i}/2^{m_i}$ and $3^{\ell_j}/2^{m_j}$ have orders that are powers of two. Raise the first to $\ell_j$, the second to $\ell_i$, and divide. It follows that

$$
h_p\mid |\ell_i m_j-\ell_j m_i|,
\qquad 0<|\ell_i m_j-\ell_j m_i|\le 2m_j/m_i .
$$

The upper bound follows by subtracting the two convergents and using their errors below $1/m_i^2$ and $1/m_j^2$. Thus for every sufficiently large nonexceptional prime, successive occurrences are separated by at least $(\ln p)/8$ on the $\ln m$ axis. There are $O(1+\ln m_N/\ln p)$ occurrences through index $N$.

Sum the costs $1/p$ of occurrences. The exceptional and finitely many small primes cost $O(N)$. For the others up to $m_N^3$ the cost is $O(\ln m_N)$ by the harmonic sum bound and $\sum_p 1/(p\ln p)<\infty$. For the latter, primes in $(x,2x]$ with $x$ a power of two divide $\binom{2x}{x}\le4^x$, so their number is $O(x/\ln x)$ and the dyadic bounds sum. Larger primes cost $O(1)$ per index since $\ln T_{m_i}=O(m_N(\ln m_N)^2)$. Using $-\ln(1-1/p)\le2/p$ gives

$$
\sum_{i\le N}-\ln\beta_{m_i}=O(N+\ln m_N).
$$

An infinite subsequence of bounded averages precludes divergence of every term to infinity. In particular, a common limit across both signs would require $\ln m_N/N\to\infty$. The argument supplies a necessary growth condition only.
