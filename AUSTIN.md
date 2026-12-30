# How maximal correlation can vanish at equality in Austin's bound

Pick $k\ge2$ independent uniform matrices $X_i\in M_n(\mathbb F_p)$ for a prime $p$. Fix an offset $b$ and condition on

$$
U=b+\sum_{i=1}^k X_i\in\mathrm{GL}_n(\mathbb F_p).
$$

All claims below refer to this accepted law unless stated otherwise. Taking $k=3,b=0$ gives the [original triple](PROOF.md). Taking $k=2$ with offset $b$ gives the ends at **each fixed** middle $B=b$. Write

$$
\delta_r=\prod_{j=1}^r(1-p^{-j}),\qquad
L_r=\delta_r^{-1}=L_p(1,V_r),\qquad D_r=\log_2 L_r
$$

with $L_0=1$. The [local factor calculation](PROOF.md#2-comparing-the-actual-definitions) uses the unramified parameter with Frobenius eigenvalues $1,p^{-1},\ldots,p^{1-r}$. All information is in bits.

**Main result.** For whole matrices,

$$
\mathrm{TC}=D_n,\qquad \mathrm{DTC}=(k-1)D_n,\qquad
\rho_{\max}(X_S,X_{S^c})=\frac1{p^n-1}
$$

for every nonempty proper $S$ of matrix indices. Thus $\mathrm{DTC}=(k-1)\mathrm{TC}$ attains the upper bound in [Austin, Lemma 4.13](https://arxiv.org/pdf/1809.10272v4#page=21) even as maximal correlation across every such split tends to zero. For $k=3$, marginalizing any one matrix leaves an independent pair. A split here uses **all** the matrices, for example $A$ versus $(B,C)$.

**Where the information goes.** Across a split, the largest nonconstant singular value shrinks. The sum of squares of all nonconstant singular values, **counting multiplicities**, is $L_n-1$. Even the rank-one frequencies alone contribute exactly $1/(p-1)$. In fact the sum up through rank $r$, including the constant, is $L_r$ in every dimension $n\ge r$. This recovers an entire sequence of local factors from one finite distribution.

## 1. Austin's identity and the equality case

For a finite tuple $Y$ with coordinates $Y_i$ and remaining coordinates $Y_{-i}$, use

$$
\begin{aligned}
\mathrm{TC}(Y)&=\sum_i H(Y_i)-H(Y),\\
\mathrm{DTC}(Y)&=H(Y)-\sum_i H(Y_i\mid Y_{-i}),\\
\mathrm{TC}(Y)+\mathrm{DTC}(Y)&=\sum_i I(Y_i;Y_{-i}).
\end{aligned}
$$

The last line is [Austin, Lemma 4.3(c)](https://arxiv.org/pdf/1809.10272v4#page=16). The model varies his [zero-sum Example 4.11](https://arxiv.org/pdf/1809.10272v4#page=20) by allowing the sum to range over a set of positive density.

For every assignment of $k-1$ matrices exactly $|\mathrm{GL}_n|$ values of the last matrix work. Every proper marginal is a uniform product. The full entropy is $kn^2\log_2 p-D_n$, and the information across any split into two nonempty sides is $D_n$. The displayed identities give the claimed TC and DTC. For the original triple this says

$$
I(A;C\mid B=b)=\mathrm{DTC}(A,B,C)-\mathrm{TC}(A,B,C)=D_n
$$

for every $b$. The two-variable law at fixed $b$ itself has $\mathrm{TC}=\mathrm{DTC}=D_n$.

Within each side of a split replace the last matrix by that side's sum. This is a bijection. All unused coordinates are independent uniforms, independent also of the two sums. The sums have the accepted two-matrix law. Thus maximal correlation reduces to the same two-matrix problem for every split. The independent extra coordinates contribute only zero singular values. Indeed conditioning any test function on its side's sum preserves cross-covariance and can only reduce variance.

## 2. The largest singular value and the sum of squares

For two variables $X,Y$, let $T f=\mathbb E[f(X)\mid Y]$ on probability-weighted $L^2$ spaces. The maximum correlation of centered, unit-variance functions is the largest singular value on the mean-zero subspace. In this section let $s_i$ be **all** singular values on that subspace, including ties. Their squares are the [principal inertia components](https://arxiv.org/abs/1704.00820). If $R=P_{XY}/(P_XP_Y)$ on the product of the marginal supports, then

$$
\rho_{\max}^2=\max_i s_i^2,\qquad
\sum_i s_i^2=\mathbb E_{P_XP_Y}(R-1)^2=\chi^2(P_{XY}\Vert P_XP_Y).
$$

The sum follows by expanding the squared norm of the centered kernel $R-1$ in orthonormal bases. Here $R$ for a whole-matrix split is $L_n$ on the allowed set and zero elsewhere. This special two-valued density gives

$$
2^{\mathrm{TC}}=2^{\mathrm{DTC}/(k-1)}=1+\sum_i s_i^2=L_n .
$$

The passage from the sum of squares to Shannon information uses the constant density on the support. In general Jensen's inequality only gives $I(X;Y)\le\log_2(1+\chi^2)$.

**Consequence for short reports.** If one side reports only $m$ possible values via a deterministic function $g$, the centered functions of $g(X)$ have dimension $m-1$. The restriction of $T$ to them has squared norm at most $\rho_{\max}^2$ on each unit basis vector. Hence

$$
I(g(X);Y)\le\log_2\left(1+\frac{m-1}{(p^n-1)^2}\right).
$$

Keeping even $c>0$ bits requires at least $1+(2^c-1)(p^n-1)^2$ values. The original two sides share $D_n$ bits.

## 3. Rank by rank, including groups of columns

Take any $r$ columns of a single matrix as $X$, with $1\le r\le n$, and let $Y$ be **everything else**. All formulas are unchanged by a permutation of columns and the corresponding permutation of the offset. Given $Y$, the other $n-r$ columns of $U$ span an $(n-r)$-space $W$. The free summed columns must project to an ordered basis of $\mathbb F_p^n/W$. The allowed density is $\delta_r$, giving $I(X;Y)=D_r$. Observing just the first $r$ columns of *every* matrix instead gives the different entropy deficit $D_n-D_{n-r}$ from [the prefix calculation](PROOF.md#1-counting-fibers).

For the cut $X$ versus $Y$, a frequency matrix $F\in M_{n,r}(\mathbb F_p)$ of rank $d>0$ contributes one squared singular value

$$
s_d^2=\frac{1}{\prod_{i=0}^{d-1}\big[(p^{n-i}-1)(p^{r-i}-1)\big]}.
$$

Consequently

$$
\rho_{\max}^2=\frac{1}{(p^n-1)(p^r-1)}.
$$

**Proof.** Expand functions of the uniform $X$ in additive characters with phases $\mathrm{tr}(F^\top X)$. The images of distinct characters under $T$ are orthogonal. Indeed translate $X$ by any matrix of that shape and compensate in the same columns of a second matrix. This preserves the law and multiplies the two images by their respective phases under the induced translation on $Y$. Some translation separates any two distinct frequencies, forcing their inner product to vanish.

Given $Y$, the conditional free columns are a translate of uniform lifts of a uniform basis in the quotient. The character average vanishes unless every column of $F$ annihilates $W$. The subspace $W$ is uniform by left invariance of $U$. The probability of this containment is

$$
\prod_{i=0}^{d-1}\frac{p^r-p^i}{p^n-p^i},
$$

by comparing ordered independent $d$-tuples in the annihilator and the whole dual space. On containment the quotient frequency still has rank $d$. By the [matrix character sum](PROOF.md#3-why-correlation-tends-to-zero), the absolute conditional mean is $1/\prod_{i=0}^{d-1}(p^{r-i}-1)$. Squaring and multiplying by the containment probability gives the formula. Rank one attains the maximum. At $r=n$ this proves the whole-matrix assertion.

**Multiplicity.** The number of frequencies of rank $d$ is

$$
N_{n,r,d}=\prod_{i=0}^{d-1}\frac{(p^n-p^i)(p^r-p^i)}{p^d-p^i}.
$$

Factor a rank-$d$ matrix as an injective map after a surjection and divide by the number of basis changes in dimension $d$. Both ambient dimensions cancel in the product. We obtain

$$
N_{n,r,d}s_d^2=\frac{p^{-d}}{\delta_d}=L_d-L_{d-1},\qquad
1+\sum_{d=1}^a N_{n,r,d}s_d^2=L_a\quad(0\le a\le r).
$$

These sums are spectral identities. A rank cutoff need not itself be an observable.

For $p=2,n=r=3$ the squared maximum is $1/49$. The exact decomposition is

| Rank | Number of frequencies | Squared singular value per frequency | Total |
|---:|---:|---:|---:|
| 1 | 49 | 1/49 | 1 |
| 2 | 294 | 1/441 | 2/3 |
| 3 | 168 | 1/441 | 8/21 |

Adding the constant gives $64/21$. At fixed $p$, $D_n$ tends to a positive finite limit because $-\ln(1-p^{-j})=O(p^{-j})$.

## 4. Changing what counts as one coordinate

Partition each matrix into groups of whole columns, with group sizes $r_i$ across all matrices. Each group is uniform, and the joint entropy is unchanged. Thus TC stays $D_n$. Austin's sum identity and §3 give

$$
\mathrm{DTC}=\sum_i D_{r_i}-D_n .
$$

In particular let $h=D_1=\log_2(p/(p-1))$ and $\alpha_t=(1-p^{-t})/(1-p^{-n})$.

| Coordinates | TC | DTC | Squared maximal correlation of one coordinate with the rest |
|---|---|---|---|
| $k$ matrices | $D_n$ | $(k-1)D_n$ | $1/(p^n-1)^2$ |
| $kn$ columns | $D_n$ | $knh-D_n$ | $1/((p-1)(p^n-1))$ |
| $kn^2$ entries | $D_n$ | $kn^2\alpha_1h-D_n$ | $\alpha_1/(p-1)^2$ |

At fixed $k,p$ as $n$ grows, **each column shares $h$ bits with its complement, even as its maximal correlation with that complement vanishes**. At the level of single entries the alphabet is fixed, and the squared maximal correlation tends to $1/(p(p-1))$. The vanishing claim depends on which variables are compared.

**Proof for entries and partial columns.** Let a coordinate $X$ consist of $t$ specified entries in column $j$ of one matrix. Write $Y$ for all other coordinates. For a change $v$ supported on those entries,

$$
\det(U+v e_j^\top)=\det U\,(1+e_j^\top U^{-1}v).
$$

The inverse is uniform in $\mathrm{GL}_n$, so its $j$th row is uniform nonzero. The row restricted to these $t$ positions is nonzero with probability $\alpha_t$. Conditional on $Y$, the allowed set is either the full slice or the complement of an affine hyperplane. Although we computed the slope at an accepted completion, whether it vanishes is fixed by $Y$ alone since the determinant is affine in that column. Thus $I(X;Y)=\alpha_t h$.

For a nonzero frequency on the slice, averaging its character over the complement of a hyperplane has absolute value $1/(p-1)$ if parallel to the normal and zero otherwise. Given a nonzero restricted row, its direction is uniform among $(p^t-1)/(p-1)$ directions. This is also the direction of the hyperplane normal. Orthogonality under compensated translations again applies. When the full slice is allowed, every nonconstant character has mean zero. Every nonconstant squared singular value is therefore

$$
\frac{\alpha_t}{(p-1)(p^t-1)}.
$$

Taking $t=1$ gives the entry row of the table. Taking $t=n$ recovers the column result. For $p=n=2$ and $k=3$, TC is $1.4150375$ bits at all three resolutions. DTC is respectively $2.8300750$, $4.5849625$ and $6.5849625$ bits.

## 5. Near a product in Austin's transportation metric

[Austin's Example 8.2](https://arxiv.org/pdf/1809.10272v4#page=31) illustrates that a small normalized Hamming transportation distance is compatible with large DTC. Here is a coupling in the same spirit, with a fixed entry alphabet.

Let $P$ be the accepted law and $Q$ the original independent product. Put $N=kn^2$ and let $W_1$ be the minimum expected **fraction of entries changed** in a coupling. Under $Q$, $U$ is a uniform matrix. We claim

$$
1-\delta_n\le \mathbb E_Q[n-\mathrm{rank}(U)]\le
N W_1(P,Q)\le
(1-p^{-1})\sum_{j=1}^n \frac{j}{p^j-1}
\le \frac{p}{(p-1)^2}.
$$

A single entry change alters rank by at most one, giving the lower bound. For the upper bound keep the first $k-1$ matrices. Their values are independent of $U$ under $Q$. Process its columns in order. If the span $W$ of the already repaired columns has codimension $j$, choose a complement $E$ spanned by $j$ standard basis vectors, depending only on $W$. Leave the fresh column alone if outside $W$. Otherwise add a uniform nonzero vector of $E$.

On a repair, the old column is uniform on $W$, so its sum with the added vector is uniform outside $W$. The unchanged case has the same output law. Induction gives a uniform invertible matrix $U'$ independent of the retained matrices. Add $U'-U$ to the last matrix to produce exactly $P$. The expected number of edits at that step is the repair probability $p^{-j}$ times the expected weight $j(1-p^{-1})/(1-p^{-j})$ of a nonzero vector of $E$. Summing proves the claim, using the simpler bound $jp^{-j}$ for the last inequality.

Thus $W_1(P,Q)$ has order $1/N$ at fixed $p$. Meanwhile total variation equals $1-\delta_n$, and entry-level $\mathrm{DTC}/N$ tends to $(1-p^{-1})h>0$ as $n$ grows. This is an explicit calculation for this model. No converse to Austin's mixture theorem is assumed.

## Verification and scope

Run the following from the repository root with Python 3.10 or later.

~~~sh
python spectrum.py
python coordinates.py
~~~

- [spectrum.py](spectrum.py) enumerates allowed completions at each suffix. Two independent completions at the same suffix give the displacement kernel for $T^\ast T$ after averaging over suffixes. Translation by the other matrices cancels from the displacement. The code computes every eigenvalue by integer phase counts and compares rational numbers exactly. It also calculates whole-matrix TC and DTC from tuple counts at $p=n=2$, including all 16 middle values.
- [coordinates.py](coordinates.py) enumerates all nonempty slices of every column, checks the displacement law and conditional entropy losses, and propagates the repair coupling using rational probabilities. Only the displayed logarithmic entropy values and the direct entropy comparisons use floating point.
- [Recorded output](austin-results.txt) covers $(p,n)=(2,2),(2,3),(3,2),(5,1),(17,1)$. These are finite regression tests. The arguments above establish the identities for general parameters.

The entropy framework and the examples motivating the comparison are from [Tim Austin](https://arxiv.org/abs/1809.10272). For the spectral language see [Calmon et al.](https://arxiv.org/abs/1704.00820), and for the square matrix character sum see [Li and Hu](https://arxiv.org/abs/1105.4513). The rectangular calculation and its interpretation here concern the finite matrix model. They require no global reciprocity claim and give no growing-rank theorem for Collatz cycles. This is an AI-assisted research note for review.
