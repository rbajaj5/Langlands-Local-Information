# A return test using the largest spacing of powers of two

The [changed-predecessor condition](PREFIX.md) is equivalent to a statement about a single extreme spacing. No convergent indices are needed to state the test. The equivalence leaves the infinite question for $\theta=\log_3 2$ open.

## 1. The observable

Sort the $N$ numbers

$$
x_k=2^k/3^{\lfloor k\theta\rfloor},\qquad 0\le k<N,
$$

in $[1,3)$ and append the endpoint 3. Let $D(N)$ be the base-3 logarithm of the **largest ratio of consecutive entries** in this sorted list. Equivalently, $D(N)$ is the largest circular gap of $\{k\theta\}$ on the unit circle, including the gap back to zero.

Write $[A,A+W)$ for a maximal integer interval of constancy of $D$, and $W'$ for the width of the next such interval. Keep exactly the intervals with

$$
2W>A,\qquad W'>W .
$$

The second condition can be checked by $D(A+W)=D(A+2W)$. For each retained interval record the ratio $R=D(A+W)/D(A)$. Define

$$
y=\frac{\log(9/8)}{\log(32/27)}
 =\frac{2-3\theta}{5\theta-3}
 =[0;1,a_5,a_6,\ldots]
$$

by subtracting 1 from the fourth slope in [CUSPS](CUSPS.md).

**Theorem.** The following are equivalent.

1. Arbitrarily long copies of $a_5,a_6,\ldots$ occur later immediately after a 1.
2. There are retained intervals with $A\to\infty$ and $R\to y$.
3. For every $\varepsilon>0$ the union of retained intervals with $|R-y|<\varepsilon$ has upper natural density at least $1/3$ among all positive integers $N$.

Thus one need only control the support of the observed ratios. There is no assumption of a limiting distribution. The density is over sample sizes $N$, not digit positions. Section 3 computes its small-tolerance limit in terms of the preceding digits.

## 2. Proof from the three gaps

Write $p_n/q_n$ for the convergents of $\theta$, with $p_0/q_0=0/1$, and $\delta_n=|q_n\theta-p_n|$. For $n\ge2$ put

$$
A=tq_n+q_{n-1},\qquad 1\le t\le a_{n+1},\qquad
N=A+r,\qquad 0\le r<q_n .
$$

These intervals partition all $N\ge3$ because $q_1=1,q_2=2$ and $q_{n+1}=a_{n+1}q_n+q_{n-1}$. On each interval the gaps have the following lengths and counts.

| Length | Count |
|---|---:|
| $\delta_n$ | $N-q_n$ |
| $\delta_{n-1}-t\delta_n$ | $r$ |
| $\delta_{n-1}-(t-1)\delta_n$ | $q_n-r$ |

To see this, orient the circle by the sign of $q_n\theta-p_n$. For a point indexed by $k$, use the following candidate successor indices in the order of the rows above.

* For $0\le k<N-q_n$ take $k+q_n$.
* For $A\le k<N$ take $k-A$.
* For $N-q_n\le k<A$ take $k+q_n-A$.

All lie in $[0,N)$. The signed errors alternate and $\delta_{n-1}=a_{n+1}\delta_n+\delta_{n+1}$. Hence the proposed forward distances are the positive lengths in the table, all less than 1. Each is at least the distance to the true successor. Their sum with multiplicities is $q_n\delta_{n-1}+q_{n-1}\delta_n=1$ by the convergent determinant, exactly the sum of the true distances. Every candidate is therefore correct.

The third length is the sum of the first two and always occurs. Thus it equals $D(N)$. If $t<a_{n+1}$ the next interval has width $q_n$ and its height decreases by $\delta_n$. If $t=a_{n+1}$ the next interval has width $q_{n+1}>q_n$ and height $\delta_n$, down from $\delta_n+\delta_{n+1}$. So these intervals really are maximal. The initial values $D(1)=1$, $D(2)=\theta$, $D(3)=1-\theta$ are strictly decreasing.

The first width test is exactly $t=1$ because $0<q_{n-1}<q_n$. The second is exactly $t=a_{n+1}$. On a retained interval,

$$
R=\frac{\delta_n}{\delta_{n-1}}=[0;a_{n+1},a_{n+2},\ldots]=T^n\theta,
\qquad T(x)=1/x-\lfloor 1/x\rfloor .
$$

The identity follows by substituting the complete quotient after index $n$ into the convergent formula. Convergence to the irrational $y$ is equivalent to sharing longer and longer initial digit strings with $y$, since the cylinders shrink and their endpoints are rational. Occurrence positions in item 1 must be unbounded. If some bounded position worked for arbitrarily long copies, the tail would be periodic. Here $\theta$ is transcendental by [Gelfond–Schneider](https://mathworld.wolfram.com/GelfondsTheorem.html), since unique factorization rules out rationality and $3^\theta=2$ rules out algebraic irrationality. A periodic tail would make $\theta$ quadratic by the fixed point equation. This proves the first equivalence.

Every retained interval contributes $W=q_n$ integers through its endpoint $2q_n+q_{n-1}-1<3q_n$. Arbitrarily late such intervals for each tolerance imply item 3. Positive upper density for every tolerance already implies item 2, by choosing intervals successively farther out.

## 3. Exact limiting upper density

Assume the equivalent conditions above. For $L\ge1$ let $J_L$ be the indices $n\ge2$ where the next $L$ digits of $\theta$ match the first $L$ of $y$. Let $U_L$ be the upper natural density of the union of the corresponding intervals $[q_n+q_{n-1},2q_n+q_{n-1})$. Put

$$
u_* = \lim_{L\to\infty}\liminf_{n\in J_L,\ n\to\infty}
\frac{q_{n-1}}{q_n}.
$$

The limit exists by nesting, and the ratio is the reversed fraction $[0;a_n,\ldots,a_1]$. Then

$$
\lim_{L\to\infty} U_L=\frac1{2+u_*}\in[1/3,1/2].
$$

The same limit holds for the upper densities in item 3 as $\varepsilon\downarrow0$ because cylinders and ordinary neighborhoods at $y$ refine one another. If recurrence fails, the corresponding limit is zero.

Indeed let $d_L$ be the smallest positive period of the length-$L$ prefix of $y$, allowing $L$ itself. Two different matches are at least $d_L$ positions apart by overlap. In fact $d_L>L/2^{80}$ for this logarithm by [the overlap bound](LOG_RETURN.md). Write $F_1=F_2=1$ for Fibonacci numbers. The continued-fraction recursion gives $q_{n+h}\ge F_{h+1}q_n$. At the end of a matching interval the total contribution of all previous matches is at most

$$
q_n\sum_{k\ge1} F_{kd_L+1}^{-1}=o_{L\to\infty}(q_n),
$$

uniformly in $n$, by exponential Fibonacci growth. The running proportion increases on matching intervals and decreases in the gaps. Taking its limsup at the endpoints therefore gives $U_L=1/(2+\liminf_{n\in J_L,\ n\to\infty}q_{n-1}/q_n)+o(1)$, as claimed.

## 4. An actual plateau and checks

The [first six-digit match](PREFIX.md) has $n=9{,}701{,}240$. From the certified input, $a_{n+1},\ldots,a_{n+12}$ are $1,2,3,1,5,2,23,10,11,1,12,1$, while $a_n,\ldots,a_{n-11}$ in reverse order of position are $3,1,2,5,1,1,21,7,1,5,1,1$. The two rational endpoints of each twelve-digit cylinder give

$$
2.125\cdot10^{-8}<R-y<2.126\cdot10^{-8},
\qquad
0.44027250<\frac{W}{A+W}<0.44027251.
$$

This is the relative size of one interval, with no claim about the infinite upper density.

Run `python -m unittest -v test_three_gaps`. The [tests](test_three_gaps.py) sort actual normalized powers using exact rational comparisons, verify the largest spacing and its plateaus, and check the selector and returned ratio against independently enclosed continued fractions.
