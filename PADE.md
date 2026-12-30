# A 2-adic obstruction for logarithm approximants

The [digit test in ULTRAFILTER §3](ULTRAFILTER.md) asks for a convergent $r/q$ of a transformed logarithm ratio $\xi$ with $q>1$ and $\gcd(q,M)=1$, where $M=4Q$ and $Q$ is odd. **All four direct diagonal Padé constructions below have even reduced denominator at every depth.** The obstruction occurs before testing the next digit.

For the original $\theta=\ln 2/\ln 3$, neither the Taylor ratios nor the Padé ratios below give any returning convergent, even with independent truncation orders. These results concern the rational approximants themselves. Continued fractions extracted from certified enclosures of the logarithms remain valid.

## 1. The four transformed logarithms

Write $\xi=\ln X/(M\ln Y)$ by substituting the slopes from [ULTRAFILTER.md](ULTRAFILTER.md). In the first row $1\le c\le M$ satisfies $c\equiv0\pmod Q$ and $c\equiv3\pmod4$.

| Direction | $X$ | $Y$ |
|---|---:|---:|
| $(0,1)$ | $3^c/2$ | $3$ |
| $(3,1)$ | $27/2$ | $3$ |
| $(5,3)$ | $243/8$ | $9/2$ |
| $(3,5)$ | $32/27$ | $4/3$ |

Use $v_2(2)=1$, $H_j=\sum_{k=1}^j1/k$, $H_0=0$. For $n\ge1$ put

$$
Q_n(x)=\sum_{j=0}^n\binom nj^2x^j,\qquad
P_n(x)=2\sum_{j=0}^n\binom nj^2(H_j-H_{n-j})x^j,\qquad
L_n(x)=P_n(x)/Q_n(x).
$$

These are the diagonal Padé approximants of $\ln x$ at $1$. To see this, decompose $(n!)^2/\prod_{j=0}^n(z-j)^2$ into partial fractions. The double and simple pole coefficients at $j$ are $\binom nj^2$ and $-2\binom nj^2(H_j-H_{n-j})$ by evaluation and differentiation after removing the double pole. Multiply by $e^{zu}$ and sum residues at the finite poles. The result is $uQ_n(e^u)-P_n(e^u)$. Each coefficient through $u^{2n}$ vanishes since multiplication by $z^k$ for $k\le2n$ leaves decay at least $1/z^2$ at infinity. Substituting $u=\log(1+t)$ formally gives

$$
Q_n(1+t)\log(1+t)-P_n(1+t)=O(t^{2n+1}). \tag{1}
$$

## 2. Exact valuations

For positive rational $x$ with $v_2(x)\ne0$,

$$
v_2(L_n(x))=1-\lfloor\log_2 n\rfloor. \tag{2}
$$

Indeed $L_n(1/x)=-L_n(x)$ by reversing both sums, so take $v_2(x)>0$. Then $Q_n(x)$ is a 2-adic unit. Among $1,\ldots,n$ the largest power of 2 divides just one integer, giving $v_2(H_n)=-\lfloor\log_2 n\rfloor$. The constant term $-2H_n$ therefore has strictly smaller valuation than every other term of $P_n(x)$.

At the unit $3$ the answer differs. We have $L_1(3)=1$, $L_2(3)=12/11$, $L_3(3)=56/51$, of valuations $0,2,3$ respectively. For every $n\ge4$,

$$
v_2(L_n(3))=2. \tag{3}
$$

Write $s_2(n)$ for the binary digit sum. Since

$$
Q_n(3)=[z^n](1+4z+3z^2)^n
=\sum_{2j+l=n}\frac{n!}{j!^2l!}4^l3^j,
$$

the term indexed by $l$ has valuation $2s_2(j)+s_2(l)-s_2(n)+2l$ by $v_2(a!)=a-s_2(a)$. This is at least $s_2(n)+l$ since $s_2(n)\le s_2(j)+s_2(l)$ and $s_2(l)\le l$. Equality holds for the smallest $l=n\bmod2$, the unique minimum. Thus $v_2(Q_n(3))=s_2(n)+(n\bmod2)$.

Now substitute $t=2$ in the 2-adic series (1). For $k\ge2n+1$ the term of degree $k$ has valuation at least $k-\lfloor\log_2 k\rfloor$ because $Q_n(1+t)$ has integer coefficients. This lower bound is nondecreasing and tends to infinity. After division by $Q_n(3)$ the error has valuation at least

$$
2n+1-\lfloor\log_2(2n+1)\rfloor-s_2(n)-(n\bmod2)\ge3
$$

for $n\ge4$. Check $n=4$ directly and use $2n-2\lfloor\log_2 n\rfloor-2\ge3$ for $n\ge5$. The 2-adic series $\log(1+2)=2-2+8/3-4+\cdots$ has valuation 2, with all terms after $-4$ divisible by 8. This proves (3).

## 3. Which tests fail?

In the last two rows (2) gives $v_2(L_n(X)/(M L_n(Y)))=-2$. In the first two rows even independent orders give $v_2(L_n(X)/(M L_m(3)))\le1-2-0=-1$. In every case the denominator fails the coprimality test.

For $\theta$ itself, a reduced fraction $\ell/m$ with $4\mid\ell+m$ must have both entries odd. The ratio $L_n(2)/L_j(3)$ can have valuation zero only for $j=1$ and $n=2,3$. These two values are $9/13$ and $131/189$. The first fails the sum test. The second differs from $\theta<2/3$ by more than $5/189>1/189^2$, excluding a convergent.

## 4. Taylor truncations

For $d=2,3$ use

$$
T_N(d)=\sum_{k=0}^{N-1}\frac1{(2k+1)d^{2k+1}},\qquad
T_\infty(d)=\tfrac12\ln\frac{d+1}{d-1}.
$$

For all $N,J\ge1$, $T_N(3)$ is 2-integral and $v_2(T_J(2))=-(2J-1)$ by its last term. Thus the reduced numerator of $T_N(3)/T_J(2)$ is divisible by $2^{2J-1}$, excluding the sum test.

There is also a real obstruction on the diagonal. With $R_d=T_\infty(d)-T_N(d)$ and $b_d=1/((2N+1)d^{2N+1})$, geometric comparison gives $b_d<R_d<b_d/(1-d^{-2})$. Hence $R_3/R_2<(9/8)(2/3)^{2N+1}\le1/3$. Using $T_N(3)\ge1/3$ and $T_N(2)<T_\infty(2)<2/3$ gives

$$
\frac{T_N(3)}{T_N(2)}-\theta
=\frac{T_N(3)R_2-T_N(2)R_3}{T_N(2)T_\infty(2)}
>\frac{R_2}{4}>\frac1{8(2N+1)4^N}.
$$

The reduced denominator $m$ exceeds the numerator, which is at least $2^{2N-1}$. Thus $m^2$ times the error exceeds $4^N/(32(2N+1))$, greater than one for $N\ge5$. The denominators for $N=2,3,4$ are $351,21303,5379291$, so the preceding error bound excludes these too. Only $N=1$ gives a convergent, $2/3$, and it fails the sum test.

[Exact checks](test_pade.py) run with `python -m unittest -v test_pade`. They cover the Padé coefficients, exceptional orders, transformed fractions and rational Taylor bounds. The proofs above cover all orders. Whether the actual convergents return at unbounded depth remains open here.
