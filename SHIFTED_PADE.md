# A Padé construction that enforces every residue test

For the four logarithmic slopes in [MEDIANT.md](MEDIANT.md), a shifted pair of Padé approximants produces primitive fractions on the prescribed lines at **every depth and every order** $n\ge2$. Their real errors decay exponentially, uniformly in the depth. This removes the [direct Padé obstruction](PADE.md).

The remaining issue is the reduced denominator. We bound the real error on both sides by a computable rational number. All 992 tested fractions have denominators too large to be convergents. This construction does not prove unbounded returns.

## 1. Construction

Let $M=4Q\ge12$ with $Q$ the product of the odd primes through the chosen depth. Here $n$ denotes the Padé order. Write $y=\ln X/\ln Y$ and use the following data.

| Target | $X$ | $Y$ | $c$ |
|---|---:|---:|---:|
| $(0,1)$ | $2$ | $3$ | $Q(3Q\bmod4)$ |
| $(3,1)$ | $2$ | $3$ | $3$ |
| $(5,3)$ | $3$ | $9/2$ | $3$ |
| $(3,5)$ | $2$ | $4/3$ | $3$ |

In the first row $Q\mid c$ and $c\equiv3\pmod4$. With $L_n=P_n/Q_n$ from [PADE §1](PADE.md) and $L_0=0$, put

$$
R=\frac{12M}{27M+1},\quad \lambda=\frac{c}{3M+1},\quad
\Delta_n=L_{n-1}(R)-L_n(R).
$$

Use the reduced fraction with positive denominator

$$
\frac Pq=\frac{A_n}{B_n},\qquad
A_n=L_n(XR)-L_n(R)-\lambda\Delta_n,\qquad
B_n=L_n(YR)-L_{n-1}(R).
$$

**Theorem.** For $n\ge2$ we have

$$
q>1,\qquad \gcd(q,M)=1,\qquad P\equiv cq\pmod M,\qquad
\frac{\Delta_n}{12}<\frac Pq-y<20\Delta_n,\qquad
0<\Delta_n<12^{1-n}.
$$

## 2. Simultaneous local control

At any prime $p$ and positive rational $x$ with $v_p(x)>0$ we claim

$$
v_p\left(\frac{L_n(x)+2H_n}{2}\right)\ge v_p(x),\qquad
H_n=\sum_{i=1}^n1/i. \tag{1}
$$

The denominator $Q_n(x)=\sum_{j=0}^n\binom nj^2x^j$ is a unit. After multiplying the expression inside the valuation by $Q_n(x)$ the constant term vanishes. The coefficient of $x^j$ for $j\ge1$ is

$$
\binom nj^2 (H_j+H_n-H_{n-j}).
$$

Let $J=\lfloor\log_p j\rfloor$. For each $n-j<i\le n$,

$$
v_p\binom nj\ge v_p(i)-J.
$$

Indeed for every $h\le J$ the $j$ integers in that interval include at least $\lfloor j/p^h\rfloor$ multiples of $p^h$, covering the contribution from $j!$. For $h>J$ the denominator contributes nothing, while $i$ alone contributes at each $h\le v_p(i)$. This bounds the coefficient valuation below by $-J$ for both $H_j$ and the remaining sum. Since $j-J\ge1$, each term has valuation at least $v_p(x)$, proving (1).

For every $p\mid M$, all of $R,XR,YR$ have valuation at least $v_p(M)$, including the fractions with denominators 2 and 3. In the ring of rationals with denominator coprime to $M$, (1) gives

$$
\frac n2\Delta_n\equiv1,\qquad
-\frac n2 B_n\equiv1,\qquad
-\frac n2 A_n\equiv\lambda\equiv c\pmod M .
$$

Here the change of order contributes exactly $-2(H_n-H_{n-1})=-2/n$ to $L_n(R)-L_{n-1}(R)$. Thus division by a unit gives the required reduced congruence and coprimality.

## 3. Real error bounds

For $0<x<1$ put $E_n(x)=L_n(x)-\ln x$. The exact remainder is

$$
E_n(x)=\frac1{Q_n(x)}\int_x^1
\left(\frac{(1-t)(t-x)}t\right)^n\frac{dt}{t}.
$$

Indeed expand $(1-t)^n(t-x)^n$ in powers of $t$ and integrate after dividing by $t^{n+1}$. The $t^n$ coefficient is $Q_n(x)$, giving $-Q_n(x)\ln x$. All other terms integrate to polynomials in $x$ of degree at most $n$, since a monomial $t^{a+b}x^{n-b}$ gives powers $x^{n-b}$ and $x^a$. The integral vanishes to order at least $2n+1$ at $x=1$ by rescaling the interval to $[0,1]$. The polynomial part therefore equals $P_n(x)$ by [the Padé identity](PADE.md).

For fixed $n$ this positive integral divided by $Q_n(x)$ decreases as $x$ increases to 1. Inversion gives $E_n(1/x)=-E_n(x)$. Since $7/16<R<4/9$ and $R\le XR,YR\le1/R$, the absolute errors at both shifted arguments are at most $E_n(R)$. The kernel at $R$ is bounded by $(1-\sqrt R)^2$ and Pascal's identity gives $Q_n(R)\ge(1+R)Q_{n-1}(R)$. Thus

$$
0<E_n(R)\le\frac{(1-\sqrt R)^2}{1+R}E_{n-1}(R)
<\frac1{12}E_{n-1}(R),
$$

using $\sqrt R>21/32$. Write $E=E_{n-1}(R)$. Then $11E/12<\Delta_n<E<12^{1-n}$ since $E_0(R)=-\ln R<1$.

Now $B_n=\ln Y+E_n(YR)-E$ lies strictly between $1/4-13/144=23/144$ and 2. Indeed $\ln(4/3)>1/4$ and $\ln(9/2)<2$. With $d=y-\lambda$ we have

$$
A_n-yB_n=dE+E_n(XR)-yE_n(YR)-(1-\lambda)E_n(R).
$$

The last three terms together have magnitude at most $(2+d)E/12$. The inequalities $5/8<\theta<7/11$ for $\theta=\ln2/\ln3$ imply $5/8<y<5/2$, and $0<\lambda<1/4$. Thus $3/8<d<5/2$, giving

$$
\frac{17}{96}E<A_n-y B_n<\frac{23}{8}E .
$$

Dividing by $B_n$ and using $11E/12<\Delta_n<E$ proves the two error bounds.

## 4. When does this supply an actual denominator pair?

The rational step has an exact expression

$$
\Delta_n=\frac{2(1-R)^{2n-1}}{n Q_n(R)Q_{n-1}(R)}.
$$

After clearing denominators the polynomial in $R$ has degree at most $2n-1$ and vanishes to order at least $2n-1$ at $1$ by the Padé identities. Its value at zero is $2/n$.

We can now exclude $q=1$ even for the largest slope. Since $R>7/16$,

$$
\Delta_2=\frac{(1-R)^3}{(1+R)(1+4R+R^2)}
<\frac{729}{23\cdot753}<\frac1{23}.
$$

Hence $E\le E_1(R)<12\Delta_2/11<1/21$. In every row $Y^3/X\ge32/27$. Expanding $3B_n-A_n$ as in §3 and dropping the nonnegative term $(1-\lambda)E_n(R)$ gives

$$
3B_n-A_n\ge\ln(32/27)-4E_n(R)-3E
>\frac{10}{59}-\frac{10}{63}>0,
$$

using $\ln x>2(x-1)/(x+1)$ for $x>1$. Thus $0<P/q<3$, impossible for $q=1$ since $P\equiv3q\pmod4$.

Put $H=q^2\Delta_n$ using the **reduced** denominator. We obtain the following tests.

* If $H\le1/40$, the error is below $1/(2q^2)$. Legendre's theorem gives a convergent of $y$ and [MEDIANT §2](MEDIANT.md) supplies the required denominator pair.
* If $H\ge12$, the error exceeds $1/q^2$, excluding a convergent.

Thus it would suffice to force $H\le1/40$ at unbounded depths. Real convergence by itself does not give this height bound.

## 5. A uniform exclusion at low orders

The same construction forces a **second congruence**. Put $D=27M+1$. For each $p\mid D$, the numbers $1/R,1/(XR),1/(YR)$ all have valuation $v_p(D)$ since $p\nmid6$. Apply (1) to the reciprocals and use $L_n(1/x)=-L_n(x)$. Both the numerator and denominator in the local calculation in §2 change sign, so $P/q\equiv\lambda\pmod D$. Here $3M+1$ is a unit modulo $D$ because the gcd divides 8 and both integers are odd. Combining this with the congruence modulo $M$ gives

$$
M(27M+1)\mid (3M+1)P-cq .
$$

Since $\lambda<y<P/q<3$, the integer on the right is positive and less than $3(3M+1)q$. Consequently

$$
q>\frac{M(27M+1)}{9M+3}>2M.
$$

Also $Q_j(R)\le(1+\sqrt R)^{2j}$ by squaring the binomial sum. The exact step in §4 gives

$$
\Delta_n\ge\frac{2}{n}\left(\frac{1-\sqrt R}{1+\sqrt R}\right)^{2n-1}
>\frac{2}{n\,5^{2n-1}}
$$

because $R<4/9$. Thus $H>8M^2/(n\,5^{2n-1})$. Whenever $M^2\ge(3/2)n\,5^{2n-1}$ this rules out an ordinary convergent in every row. In particular any fixed order eventually fails as depth increases. This does not decide what happens when the order grows faster.

## 6. Exact checks

[Exact tests](test_shifted_pade.py) cover the four rows, orders 2 through 32 and depths ending at the primes 3 through 23. They verify the congruences and both error inequalities using rational endpoints for the logarithms. The **smallest** $H$ in these 992 cases lies between $2^{120}$ and $2^{121}$. It occurs at $M=12$, order 2, on the $(3,5)$ row with $q=7{,}977{,}080{,}439{,}413{,}302{,}019$. None of these constructed fractions supplies an actual pair. Run `python -m unittest -v test_shifted_pade` from the repository root.
