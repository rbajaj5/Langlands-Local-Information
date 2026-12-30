# Maximal correlation at critical entry bias

**Proposed theorem for review.** This note gives a local estimate for the independent determinant experiment in [Section 4](../PROOF.md). All limits are as $n\to\infty$. No global reciprocity statement is involved.

## 1. A formula in terms of the best row or column

Assume the three matrices are jointly independent before the determinant test. Fix a supported middle value $b$ and put $s=b+\Omega$, including any deterministic offset. The pre-test end matrices $A,C$ are independent, with all scalar entries independent over $\mathbb F_p$, $p\ge5$. Allow the laws and prime to vary. Set $X=A$, $Y=-C-s$. The test is $E=\{X-Y\in\mathrm{GL}_n\}$. Denote the pre-test product laws of $X,Y$ by $\mu,\nu$. For each position $i$ write

$$
 f_i(u)=p\Pr(X_i=u),\qquad g_i(u)=p\Pr(Y_i=u).
$$

Assume $|f_i-1|,|g_i-1|\le\varepsilon\le K/n$ for a fixed $K$. Let $\rho_s$ denote the Hirschfeld–Gebelein–Rényi maximal correlation under the accepted law, and $\rho_*=(p^n-1)^{-1}$. A line $L$ below is one of the $n$ coordinate rows or $n$ coordinate columns. Define

$$
 M_s=\max_L\prod_{i\in L}\max_{u\in\mathbb F_p}\sqrt{f_i(u)g_i(u)}.
$$

**Theorem (proposed).** Uniformly over shifts, primes and the allowed laws,

$$
 \boxed{\displaystyle \frac{\rho_s}{\rho_*}=M_s+O_K(n^{-1/2}).} \tag{1}
$$

For $\varepsilon>0$, writing $f_i=1+\varepsilon a_i$ and $g_i=1+\varepsilon b_i$ this equivalently gives

$$
 \ln(\rho_s/\rho_*)=\frac{n\varepsilon}{2}
 \max_L\frac1n\sum_{i\in L}\max_u\{a_i(u)+b_i(u)\}+O_K(n^{-1/2}).
$$

Indeed $M_s\le e^K$ and $M_s^2\ge(1-\varepsilon^2)^n$ by averaging $f_i g_i$ over each scalar, so the logarithm is stable. Taylor remainders cost $O(n\varepsilon^2)$. Thus $n\varepsilon\to c$ alone need not specify a limit.

**Switch input.** For independent copies of the affine switch model in [the scalar proof, §5](https://github.com/rbajaj5/collatz-conditional-information/blob/3e839e3e5435898a1f585f49c2a18f327eefff8c/PROOF.md), use the relative Fourier estimate from [Collatz PR 66](https://github.com/plasma-ai/collatz/pull/66/files) at head `6e47cd1d2171921e37cca748fdf2ff7519931e6a`. For a fixed exponent-gap bound and a prime coprime to six and each common multiplier, take $t$ to be the shortest end block length, $h=2+\lceil\log_4 p\rceil$ and $J=\lfloor t/h\rfloor\ge1$. The carry estimate bounds the one-entry relative error by $(1+K_0^2e^{-\kappa J})^h-1$ for constants $K_0,\kappa>0$ depending only on the gap bound. The PR applies this to divisors of the denominator modulus. The scalar proof gives the general unit version. Thus $nh e^{-\kappa J}=O(1)$ suffices here, and $nh e^{-\kappa J}\to0$ implies $M_s\to1$. At fixed $p$ there is also the direct bound $(p-1)\cos(\pi/p)^t$ from the product of nonzero-frequency cosine factors. These bounds are sufficient. The example below computes the error exactly.

The proof uses only the two end laws. If the observations are the full switch strings, the same correlation follows by replacing each statistic by its conditional mean on its residue matrix. This preserves covariance and can only reduce variance, and all residue functions lift to strings.

## 2. The five-element field

This example uses the affine unit and gap hypotheses. It does not require a claim about the realization of a particular parity word. For $4\mid t$ use three blocks of $t$ independent fair bits with weights $4^j3^{3t-1-j}$, $0\le j<3t$. The ratio of consecutive weights is $3$ modulo five. Every four switches visit all nonzero residues. For a primitive fifth root $\zeta$, each nonzero frequency over four switches has coefficient $2^{-4}$ since $\prod_{j=1}^4(1+\zeta^j)=1$ for a primitive fifth root $\zeta$. Fourier inversion gives scalar density $1+4z$ at zero and $1-z$ elsewhere, with $z=2^{-t}$ and $\varepsilon=4z$. These scalar densities are relative to uniform. The two peaks of $f_i,g_i$ occur at $0,-s_i$.

Write $k_s=\max_L\#\{i\in L:s_i=0\}$, $\theta_s=k_s/n$. The best scalar match at a zero shift uses both peaks. Otherwise it uses one. Thus

$$
 M_s=(1+4z)^{k_s}[(1+4z)(1-z)]^{(n-k_s)/2},
 \qquad
 \frac{\rho_s}{\rho_*}
 =\exp\left(\frac{c}{8}(3+5\theta_s)\right)+o(1)
 \quad(n\varepsilon\to c).
$$

In particular, when $n=2^t$ and $c=4$,

| Shift $s$ | Limit of $(5^n-1)\rho_s$ |
|---|---:|
| Minimum over all shifts, attained asymptotically by all entries nonzero | $e^{3/2}$ |
| Typical independent middle entries, with any deterministic offset | $e^2$ in probability |
| Maximum over all shifts, attained asymptotically when one line is zero | $e^4$ |

For the typical case, before testing each zero indicator has mean $1/5+O(1/n)$. Hoeffding's inequality on each line and a union bound over $2n$ lines give $\theta_s=1/5+O_{\Pr}(\sqrt{\ln n/n})$. This survives acceptance since its probability is bounded below uniformly. Boundedness in (1) gives the same typical limit for the mean ratio. The essential supremum over the middle gives the maximum since all middle matrices occur. The mean of fiber correlations and the supremum are distinct quantities. Here the mean refers to the average of the individually optimized correlations, with no interchange of the supremum and expectation.

## 3. Determinant conditioning and a lower bound

Let $\delta=\prod_{j=1}^n(1-p^{-j})$. For any fixed translate of one end, expose its columns successively. Given $n-j$ linearly independent columns, their span has codimension $j$. Solve for $j$ pivot coordinates after freezing the others. Independence puts the probability of membership between $((1-\varepsilon)/p)^j$ and $((1+\varepsilon)/p)^j$. Multiplying success bounds and telescoping shows that the acceptance probability given either end, and its average $Z$, differ from $\delta$ by at most

$$
 \sum_{j\ge1}\left(((1+\varepsilon)/p)^j-p^{-j}\right)
 =\frac{p\varepsilon}{(p-1-\varepsilon)(p-1)}=O_K(n^{-1}).
$$

Convexity bounds the lower deviation by the same sum. Since $\delta\ge1-1/(p-1)$, the accepted marginals have densities $1+O_K(n^{-1})$ relative to their respective pre-test laws, pointwise.

Choose a maximizing line and maximizing vector $v$ on it. The events $X_L=v$ and $Y_L=v$ cannot both occur after testing. For their accepted probabilities $a,b$, the absolute correlation of their indicators is $\sqrt{ab/((1-a)(1-b))}$. Their pre-test geometric mean is $p^{-n}M_s$. This gives $\rho_s/\rho_*\ge M_s-O_K(n^{-1})$.

## 4. Removing frequencies of rank at least two

Divide the test kernel by $\delta$. In the additive characters $\chi_H(x)=\exp(2\pi i\langle H,x\rangle/p)$, with the entrywise dot product, its expansion is

$$
 \frac{1_{\mathrm{GL}_n}(x-y)}{\delta}
 =1+\sum_{r=1}^n\lambda_r\sum_{\operatorname{rank}H=r}
       \chi_H(x)\overline{\chi_H(y)},\qquad
 \lambda_r=\frac{(-1)^r}{\prod_{j=n-r+1}^n(p^j-1)}.
$$

This is the frame calculation in [Section 3](../PROOF.md). In particular $\lambda_1=-\rho_*$. Use $L^2(\mu)$ and $L^2(\nu)$ for the two ends, so each character has unit norm. A character synthesis map takes coefficients to the corresponding sum of characters.

Partition rank-$r$ indices by one chosen invertible $r$ by $r$ minor, using at most $\binom nr^2$ classes. The $r$ rows and $r$ columns containing that minor determine the entire matrix by the Schur complement. In each class the Gram matrix on those coordinates has norm at most $(1+\varepsilon)^{2nr}$ by compression of the product Fourier Gram matrix. The remaining coordinates multiply it entrywise by a positive semidefinite matrix with unit diagonal, preserving the bound by the Schur product theorem. Concatenating classes bounds the squared synthesis norm by $\binom nr^2 e^{2Kr}$ for each end. Thus the operator norm of all terms of rank at least two, divided by $\rho_*$, is bounded by

$$
 \sum_{r=2}^n \binom nr^2 e^{2Kr}
       \delta^{-1}p^{-(r-1)(n-r/2)}
 =o_K(n^{-1}).
$$

Indeed $\sum_{j=n-r+1}^{n-1} j=(r-1)(n-r/2)$ and $r\le2(r-1)$, so a geometric series with ratio $n^4 e^{4K}5^{-n/2}$ suffices. This avoids a potentially exponential loss from taking the maximum density on the entire matrix.

## 5. Centered rank-one Gram matrices

For either end let $G$ be the Gram matrix of the **centered** rank-one characters in its input law. Partition their indices as follows.

- Each line gets all frequency vectors supported on that line with at least two nonzero entries.
- The other indices consist of singletons and matrices with at least two nonzero rows and at least two nonzero columns.

For a line $L$, let $D_L$ be multiplication by its relative input density on the uniform line space, written in the orthonormal Fourier basis. For example on the first end this density is $f_L=\prod_{i\in L}f_i$. Let $P$ on that line project onto frequencies with at least two nonzero entries. We claim, in operator norm,

$$
 G=\left(\bigoplus_L P D_L P\right)\oplus I+O_K(n^{-1/2}), \tag{2}
$$

where compressions are on their ranges. The identity acts on the other indices. We give details because thin supports and the multiplicity of shared entries matter at this scale.

### 5.1. Support bounds

Each rank-one support is a nonempty rectangle $R=I\times J$. Call it thick if both sides have size at least two. In a scalar Fourier Gram matrix the diagonal is one, the operator norm distance to the identity is at most $\varepsilon$, and the block from zero to all nonzero frequencies has norm at most $\varepsilon$. These facts follow from unitary conjugation of the scalar density. In particular the vector of character means for exact support $R$ has norm at most $\varepsilon^{|R|}$ by tensorization and restriction.

For disjoint supports the centered block is exactly zero by independence. For intersecting distinct supports $R,S$, put $d=|R\triangle S|$. Their uncentered block has norm at most $e^{2K}\varepsilon^d$. To see this, enlarge the index sets to allow arbitrary nonzero frequencies on the exclusive parts and any full-support rank-one frequency on the intersection. The original block is a row and column restriction of the resulting tensor product. Every exclusive coordinate costs at most $\varepsilon$. On the intersection one pivot row and column determine a rank-one matrix, so the argument of §4 gives norm at most $(1+\varepsilon)^{2n}$. Centering adds at most $\varepsilon^{|R|+|S|}$, so $C_K\varepsilon^d$ bounds the centered block. A matrix of block norm bounds controls the operator norm by applying it to the vector of component norms.

### 5.2. Each thick diagonal block is close to identity

On a fixed thick rectangle take two crosses, each the union of a pivot row and column, choosing different rows and different columns. Their overlap has exactly two entries. Replace the input laws on those two entries by uniform laws. The old uncentered Gram is between $(1-\varepsilon)^2$ and $(1+\varepsilon)^2$ times the new one in positive semidefinite order, by pointwise density comparison.

The new Gram splits according to the two shared frequencies, since they are now orthogonal. Within each class the two remaining parts of the crosses are disjoint and each separately determines the frequency matrix once the shared values are fixed. On either part the sum of squared off-diagonal entries of each Gram row is at most

$$
 (1+\varepsilon^2)^{2n}-1=O_K(1/n).
$$

Indeed a scalar row has squared off-diagonal mass at most $\varepsilon^2$, and projection of the frequency indices to that part is injective within the class. Apply Cauchy–Schwarz to the product of the two rows off the diagonal. Other factors have modulus at most one. The absolute off-diagonal row sum is $O_K(1/n)$, giving this same norm bound for the deviation from identity. Restoring the two input laws costs $O_K(1/n)$, and centering costs at most $\varepsilon^{2|R|}$. This argument also works for a two-by-two rectangle.

### 5.3. Distinct supports involving a thick rectangle

Fix $R$ and sum over $S\ne R$ meeting it, with at least one of the two thick. For a shared pivot let $k$ be the number of differences of support on its full row and column. Then $k\ge1$ and the positions of these differences determine $S$ given $R$. Moreover $d\ge k+1$. Otherwise deleting that pivot row and column gives the same remaining rectangle for both supports. At least one such remainder is nonempty since one support is thick. Equality then forces the original supports equal by restoring the common pivot row and column indices.

A uniformly chosen pivot of $R$ lies in $S$ with probability at least $1/(1+d)$. For $\varepsilon\le1/2$ we have $(1+d)\varepsilon^d\le 2\varepsilon(2\varepsilon)^k$ since $d\ge k+1$. Averaging over pivots now gives

$$
 \sum_S\varepsilon^{|R\triangle S|}
 \le 2\varepsilon\big[(1+2\varepsilon)^{2n-1}-1\big]=O_K(n^{-1}).
$$

By symmetry the same bound holds on column sums. Thus these blocks collectively have norm $O_K(n^{-1})$.

### 5.4. Singletons and lines

Singletons have diagonal Gram blocks $I+O(\varepsilon)$ after centering, and different singleton supports have zero centered interaction. Between singleton supports and line supports of size $m\ge2$ only incidences survive. The block bounds from a given singleton sum to at most $2C_K[(1+\varepsilon)^{n-1}-1]=O_K(1)$, while from a given line support the sum is at most $C_K m\varepsilon^{m-1}=O_K(1/n)$. Taking the geometric mean bounds this interaction in norm by $O_K(n^{-1/2})$.

Two different lines can interact only at a crossing. From a given line support of size $m\ge2$, the sum of bounds over perpendicular line supports of size at least two is at most
$C_K m\varepsilon^{m-1}[(1+\varepsilon)^{n-1}-1]=O_K(n^{-1})$.
Within each line the uncentered block is exactly $P D_L P$. Centering costs at most $(1+\varepsilon^2)^n-1=O_K(n^{-1})$ by the squared norm of its mean vector. Together these prove (2).

We also need $\|P D_L(1-P)\|=O_K(n^{-1/2})$. For the constant frequency this follows from the same mean estimate. For a singleton and support of size $m\ge2$, the uncentered scalar-product block has norm at most $(1+\varepsilon)\varepsilon^{m-1}$ when incident and $\varepsilon^{m+1}$ otherwise. The incident part has the preceding rectangular row and column bounds. For nonincidences the sum from a singleton is bounded by $\varepsilon(1+\varepsilon)^n$ and from the other side by $n\varepsilon^{m+1}$. This proves the claimed estimate.

## 6. Matching the upper bound

Let $U_\mu,U_\nu$ be the two centered rank-one synthesis maps, so $G_\mu=U_\mu^*U_\mu$ and similarly for $\nu$. The squared norm of $U_\mu U_\nu^*$ is the spectral radius of $G_\mu G_\nu$ by the nonzero spectrum identity for products, hence bounded by its operator norm. By (2) each Gram norm is $O_K(1)$. Their product, up to $O_K(n^{-1/2})$, is identity off the line blocks and on each line has the form

$$
 P D_{f_L}P D_{g_L}P
 =P D_{f_Lg_L}P+O_K(n^{-1})
$$

by the last estimate in §5.4. The full multiplication operators use the same Fourier basis. Thus the squared norm is bounded by $\max(1,M_s^2)+O_K(n^{-1/2})$. As $M_s^2\ge(1-\varepsilon^2)^n$, this gives

$$
 \|U_\mu U_\nu^*\|\le M_s+O_K(n^{-1/2}).
$$

To finish, the uncentered rank-one synthesis norms are also $O_K(1)$. The squared norm of each mean vector is at most $(1+\varepsilon^2)^{n^2}-1=O_K(1)$ by summing over all supports. For arbitrary real end statistics, subtract their pre-test means and scale each to pre-test variance one. These affine changes preserve absolute correlation. The kernel expansion and §4 now give post-test means of size $O_K(\rho_*)$, since the constant term vanishes against a centered statistic. In the post-test mixed moment the rank-one term uses precisely the centered synthesis maps, again because the statistics have zero pre-test means. Consequently the absolute post-test covariance is at most

$$
 \frac{\delta}{Z}\rho_*
 \left(M_s+O_K(n^{-1/2})\right)+O_K(\rho_*^2).
$$

The post-test variances are $1+O_K(n^{-1})$ by the marginal bounds in §3, and $\delta/Z=1+O_K(n^{-1})$. Taking the supremum and using the lower bound proves (1).

## Numerical checks

Run `python3 check_critical.py` with Python 3.10+ and NumPy. The script checks the combinatorial support inequality by counting rectangle sizes and overlaps through $n=32$. For $p=5,n=2$ it builds the accepted probability tables, computes maximal correlation by SVD, checks the centered Gram product identity and the exact line optimization, and compares the witness to the full correlation. For $n=2^t$ it computes the exact scalar counts and evaluates the predicted line factors numerically. These large cases do not enumerate matrices. The [recorded run](critical_checks.txt) also checks the full nonconstant spectrum after removing the constant singular direction. The asymptotic conclusion relies on the proof above.
