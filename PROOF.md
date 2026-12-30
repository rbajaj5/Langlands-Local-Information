# A local factor measured in bits

## 1. Counting fibers

Let $M=M_n(\mathbb F_p)$, $G=\mathrm{GL}_n(\mathbb F_p)$, and $\delta=|G|/|M|$. Before conditioning, take independent uniform $A,B,C\in M$. Put $U=A+B+C$ and condition on $U\in G$. Adding a fixed offset to the sum just translates one variable.

Each ordered pair has exactly $|G|$ choices of the missing matrix. All pairs therefore remain uniform and independent. At fixed $B=b$ and $A=a$, the possible values of $C$ form the translate $G-a-b$, uniformly weighted. Thus

$$
 I(A;C\mid B=b)=\log_2 |M|-\log_2|G|=-\log_2\delta.
$$

Choosing independent columns in order gives $|G|=\prod_{i=0}^{n-1}(p^n-p^i)$. This proves $\delta=\prod_{j=1}^n(1-p^{-j})$. The density is also the additive Haar volume of $\mathrm{GL}_n(\mathbb Z_p)$ inside $M_n(\mathbb Z_p)$ of volume one, by reduction modulo $p$. Over $\mathbb Z/p^k$ higher digits do not affect acceptance and give exactly the same answer. In Austin's terminology the three-block TC is $-\log_2\delta$ and DTC is $-2\log_2\delta$, by subtracting the entropies of the uniform marginals and the uniform accepted law.

**Partial observation.** Write $A_r,B_r,C_r$ for just the first $r$ columns, $0\le r\le n$. Each independent $r$-frame has the same number of completions to a basis. Consequently the projected triple is uniform subject to its sum having rank $r$. Every pair is still independent and

$$
 I(A_r;C_r\mid B_r=b_r)=\sum_{j=n-r+1}^n-\log_2(1-p^{-j}).
$$

This gives the individual factors through successive differences, down to $j=1$.

## 2. Comparing the actual definitions

Use the following declarations in the same revision of *Challenge.lean*.

| Definition | Specialization |
|---|---|
| [LF.deg and LF.nrm](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Challenge.lean#L8037-L8039) | $q=p$, character $\chi_j(w)=p^{j\deg w}$ |
| [WD](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Challenge.lean#L8061-L8067) | $V_n=\bigoplus_{j=0}^{n-1}\chi_j$ with monodromy $N=0$ |
| [Frobenius convention](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Challenge.lean#L9284-L9285) | $\deg\Phi=-1$ |
| [WD.WeilDeligneLFactorInv](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Challenge.lean#L8104-L8115) | determinant on inertia invariants killed by $N$ |
| [eulerFactorPolynomial](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Challenge.lean#L4073-L4086) | multiset $\{p^{-j}:0\le j<n\}$ at $X=p^{-1}$ |

The characters factor through the discrete degree map, so the common kernel is open. The representation is diagonal and degree-zero elements act trivially. Since $N=0$, the determinant uses the whole space. Thus

$$
 L_p(s,V_n)^{-1}=\det(1-p^{-s}\rho(\Phi))
     =\prod_{j=0}^{n-1}(1-p^{-s-j}).
$$

At $s=1$ the inverse factor is exactly the probability $\delta$. Its reciprocal is the L-value. This sign and the degree convention matter. For $r$ observed columns retain the summands indexed by $n-r\le j<n$. No product over all primes at $s=1$ is involved. We have matched formulas, without constructing an automorphic representation.

## 3. Why correlation tends to zero

At fixed $B=b$, $A$ is uniform and independent of the uniform $U\in G$. Relabel $C$ as $Y=-C-b=A-U$. Conditional expectation is convolution with the uniform measure on $G$. Its eigenvectors are additive characters $\psi(\mathrm{tr}(D^\top A))$ for $\psi(t)=\exp(2\pi i t/p)$. For $D$ of rank $r$, the eigenvalue is

$$
 \lambda_r=\frac{(-1)^r p^{r(r-1)/2}}{\prod_{i=0}^{r-1}(p^n-p^i)}
 =\frac{(-1)^r}{\prod_{j=n-r+1}^n(p^j-1)}.
$$

This is a special case of the matrix Gauss sums of [Li and Hu](https://arxiv.org/abs/1105.4513). Here is a direct argument. Left and right multiplication preserve uniform measure on $G$, so by row and column reduction take $D=\mathrm{diag}(I_r,0)$. Negation also preserves $G$. The first $r$ columns of $U$ form a uniform ordered independent frame. Sum the character of the first $r$ diagonal entries over these frames, calling the sum $S(n,r)$.

For the first $r-1$ columns spanning $W$, sum $\psi((v_r)_r)$ over $v_r\notin W$. The sum over all vectors vanishes. The sum over $W$ vanishes too unless $W$ lies in the coordinate hyperplane $x_r=0$, when it equals $p^{r-1}$. Delete coordinate $r$ in this hyperplane. This gives $S(n,r)=-p^{r-1}S(n-1,r-1)$, starting with $S(n,0)=1$. Division by the frame count proves the formula.

For mean-zero, unit-variance functions of the two ends the largest absolute correlation is the operator norm off constants, by Cauchy–Schwarz and the character basis. A real or imaginary part attains it since the eigenvalues are real. Its value is $|\lambda_1|=1/(p^n-1)$. This tends to zero while the information tends to a finite positive sum, since $-\ln(1-p^{-j})=O(p^{-j})$ for fixed $p$. Both limits concern this matrix model.

## 4. Transfer to the rational-cycle setting

The [scalar result and its hypotheses](https://github.com/rbajaj5/collatz-conditional-information/blob/3e839e3e5435898a1f585f49c2a18f327eefff8c/PROOF.md) concern a fixed labelled family, three long switch blocks and the exact-denominator event $\gcd(Z,T)=1$. Every proper block marginal has uniform relative error $o(1)$ from the uniform law. The acceptance probability is $(1+o(1))\varphi(T)/T$. On every accepted triple the conditional likelihood ratio of the ends given the middle is therefore $(1+o(1))T/\varphi(T)$. Its log gives

$$
 I(A;C\mid B=b)=\sum_{p\mid T}\log_2 L_p(1,\mathbf{1})+o(1).
$$

Here $A,B,C$ are the original strings. The sieve controls the full modulus directly, so no growing collection of individual error terms is summed. Recording the three contributions modulo a single common $p=5$ or $17$ dividing $T$ keeps the corresponding summand. This is the rank-one connection.

For a separate determinant experiment take $n^2$ independent fair switch strings, use their block sums entrywise modulo a fixed $p$ coprime to the common slopes, and add the offsets. The Fourier estimate in §5 of the scalar proof gives uniform relative error $o(1)$ on each residue. At fixed $n,p$, multiplying the laws and restricting to invertible total matrices gives the uniform accepted model up to relative error $o(1)$. All fixed-alphabet information formulas then hold to $o(1)$. The matrix-size limit in §3 concerns the exact uniform model, with no simultaneous growth claim.

**Growing dimension.** The [critical correlation theorem](matrix/Critical-Correlation.md) studies independent end entries whose relative errors are at most $K/n$. It gives a proposed leading term for each fixed middle matrix. The [Haar comparison](matrix/Haar-Comparison.md) uses the same Fourier decomposition to study the first rank-one block of singular values. See the [audit guide](matrix/README.md) for hypotheses and finite checks.
