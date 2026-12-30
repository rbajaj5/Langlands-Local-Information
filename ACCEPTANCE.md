# When does a two-tree covariance give one hierarchy?

[The ball question](GLUING.md) concerns the words we keep. Here the observable is different. It is the accept/reject decision **before** filtering. Two proposals share switches along two paths. Does their normalized covariance define an ultrametric similarity?

**Result.** For the exact-denominator indicator in the critical family, split the switches into two halves. Under the [two-residue sieve](https://github.com/rbajaj5/collatz-conditional-information/blob/3e839e3e5435898a1f585f49c2a18f327eefff8c/PROOF.md#5-local-sieve-with-prescribed-residues), the normalized covariance is at uniform distance at least $1/16-o(1)$ from every ultrametric similarity. The finite formula below gives the exact optimum. This is a deduction using the two-tree representation and arithmetic estimates, separate from the representation theorem itself.

## 1. Using Austin and Panchenko's Theorem 2

In [Austin and Panchenko, §1, equations (8)–(10) and Theorem 2](https://arxiv.org/pdf/1301.1259#page=3), take two finite depths $r,t\ge1$ with countably many children at each internal vertex. For standard Borel marks, hierarchical exchangeability means invariance in law under independent automorphisms of the two trees acting on the whole array. The theorem gives a common measurable representation in distribution,

$$
X_{\alpha,\gamma}=F\left((V_{\alpha|a,\gamma|b})_{0\le a\le r,\ 0\le b\le t}\right).
$$

Here $\alpha|a$ is the ancestor at depth $a$, with the root at zero. The $V$ are independent uniform seeds indexed by **pairs** of vertices. This retains both ancestor paths. It does not assert a single tree containing both ball families.

For real square-integrable marks let $K(i,j)$ be the covariance of two marks whose addresses share exactly $i$ and $j$ initial edges. The diagonal is $K(r,t)$. Then

$$
K(i,j)=\sum_{a\le i,\ b\le j} w_{ab},\qquad w_{ab}\ge0 .
$$

**Proof.** Center $F$ and decompose it orthogonally over nonempty subsets of its finite set of independent inputs. Explicitly, for a subset $S$ use the conditional mean given $S$ minus the terms for all proper subsets. Each term averages to zero in any of its arguments, by independence and inclusion-exclusion. In the covariance only identical terms made entirely from shared seeds survive. The shared rectangle extends through $(i,j)$. Group squared norms by the two maximum depths used in a term, even if different inputs attain these maxima. This gives $w_{ab}$. Conversely, summing independent centered unit-variance marks at the path pairs with coefficients $\sqrt{w_{ab}}$ realizes every such table.

**Why finite symmetry alone is insufficient.** Randomly relabel a deterministic nonconstant finite table by independent uniform binary tree automorphisms. Each cell then has positive variance by transitivity, yet the sum of the cells is constant. A restriction of the representation above would have nonnegative covariances and hence positive variance of the sum. So such a relabelling alone cannot justify invoking the theorem.

## 2. A valid array for the arithmetic experiment

Take $s=r+t$ and use the fair switch cube from [the gluing note](GLUING.md#1-the-two-actual-ball-systems). Attach an independent fair bit to each nonroot vertex of the first tree via its seed paired with the second root. Use the other axis for the second tree. Read the first path in forward order and the second path in reverse order. Put the acceptance indicator $f$ of the resulting word at each leaf pair. This is explicitly of form (10), so it is hierarchically exchangeable.

Each cell has the original fair law before the test. At any specified cell, conditioning its word on acceptance recovers the labelled accepted law. Distinct children can draw the same bit. Thus the proposal array samples binary labels with replacement. We make no infinite extendibility assumption about the deterministic arithmetic table.

Let $\mu=\mathbb E f\in(0,1)$ and standardize the mark by subtracting $\mu$ and dividing by $\sqrt{\mu(1-\mu)}$. Two addresses sharing depths $(i,j)$ copy the same first $i$ and last $j$ bits and independently redraw the remaining bits. They can agree by chance beyond those depths. Conditional independence gives

$$
K(i,j)=\frac{\mathrm{Var}(\mathbb E[f\mid \eta_{1:i},\eta_{s-j+1:s}])}
{\mu(1-\mu)},\qquad K(0,0)=0,\quad K(r,t)=1.
$$

Equivalently sum $\widehat f(S)^2$ over nonempty Walsh supports contained in those exposed positions and divide by $\mu(1-\mu)$. The two calculations are checked separately.

## 3. Exact best uniform error

On the complete product define

$$
M(i,j)=\min\{K(i,t),K(r,j)\},\qquad
\Delta=\max_{i,j}\big(M(i,j)-K(i,j)\big).
$$

Nonnegative increments make $K$ nondecreasing in both coordinates, so $K\le M$. A similarity $Q$ is ultrametric here if $Q(x,z)\ge\min(Q(x,y),Q(y,z))$ with diagonal one. Ties at the top are allowed.

**Criterion.** $K$ is ultrametric exactly when $K=M$. The minimum combines two increasing prefix similarities, hence satisfies the inequality. Conversely take three corners $(\alpha,\gamma),(\alpha',\gamma),(\alpha',\gamma')$ with the indicated common depths $i,j$ between the differing labels. The inequality forces $K(i,j)\ge M(i,j)$. All needed corners occur already on a binary address grid.

**Sharp error.** Every ultrametric similarity, even one that treats different branches differently, is at sup distance at least $\Delta/2$ from $K$. With an error allowance $\varepsilon$, the same three corners force $K(i,j)+\varepsilon\ge M(i,j)-\varepsilon$. Equality in the bound is attained by

$$
Q(i,j)=\max\{0,M(i,j)-\Delta/2\}
$$

off the diagonal, with $Q(r,t)=1$. The clipping is nondecreasing, and $0\le M-K\le\Delta$ gives the error bound. The fitted table is also an Austin–Panchenko covariance. Indeed the minimum of two nonnegative increasing sequences is the integral over levels of the product of their two threshold indicators. Each product puts its mixed increment at one pair of depths. Restoring the diagonal adds nonnegative mass at $(r,t)$.

## 4. A persistent obstruction from two adjacent switches

Use $r=\lfloor s/2\rfloor$ and $t=s-r$. Let $a=r$ and $b=r+1$ be the two central switches, indexed from one. For a flip set $D$ put $J_D=\mathbb E[f(\eta) f(\eta^D)]$ under the fair law. Subscripts $a,b,ab$ denote the corresponding single and double flips.

To evaluate the covariance just before the final split, independently redraw the one or two unshared bits. For bit $a$ alone the raw product expectation is $(\mu+J_a)/2$. For both it is $(\mu+J_a+J_b+J_{ab})/4$. Subtracting $\mu^2$ and normalizing gives the exact identity

$$
M(r-1,t-1)-K(r-1,t-1)
=\frac{\mu-J_{ab}-|J_a-J_b|}{4\mu(1-\mu)}.
$$

**Arithmetic input.** The [scalar proof, §§1 and 5](https://github.com/rbajaj5/collatz-conditional-information/blob/3e839e3e5435898a1f585f49c2a18f327eefff8c/PROOF.md) has $Z=z_0+\sum_i w_i\eta_i$, $f=1_{\{\gcd(Z,T)=1\}}$, and all $w_i$ units modulo $T$. The primes dividing $T$ are at least five. Put

$$
\beta=\prod_{p\mid T}(1-1/p),\qquad
C(d)=\prod_{\substack{p\mid T\\p\nmid d}}\frac{p-2}{p-1},\qquad
\kappa=C(1)\le\beta .
$$

The products run over distinct primes. Freeze the central bits and fix the exterior of any long free interval disjoint from them. The numerator shift $d$ of a specified flip is now fixed. Simultaneous acceptance of $Z$ and $Z+d$ forbids one residue at $p\mid d$ and two at the remaining primes of $T$. The uniform sieve gives probability $(1+o(1))\beta C(d)$. Average over the frozen choices and use $\mu=(1+o(1))\beta$ to get

$$
\frac{J_a}{\mu}=\kappa+o(1),\qquad
\frac{J_b}{\mu}=\kappa+o(1),\qquad
\frac{J_{ab}}{\mu}=\frac{C_++C_-}{2}+o(1),
$$

where $C_\pm=C(w_a\pm w_b)$ since the two signs occur equally often up to negation. Each odd prime dividing $T$ divides at most one of the two shifts, because both slopes are units. Consequently

$$
C_+C_-\le\kappa,\qquad
C_++C_-\le1+C_+C_-\le1+\beta .
$$

Here the middle inequality is $(1-C_+)(1-C_-)\ge0$. In this critical family $5\mid T$ or $17\mid T$ eventually, so $1-\beta\ge1/17$. This keeps the error controlled when dividing by $1-\mu$, even if $\mu$ tends to zero. Substitution proves

$$
\Delta\ge\frac18-o(1),\qquad
\inf_{Q\ \mathrm{ultrametric}}\|K-Q\|_\infty
=\frac{\Delta}{2}\ge\frac1{16}-o(1).
$$

The constants are lower bounds. No optimality of the asymptotic constant is claimed. The finite distance formula in §3 is exact.

## 5. Checks

| $(m,\ell,b)$ | Depths $(r,t)$ | Maximizing $(i,j)$ | Exact best sup error |
|---|---|---|---|
| $(27,17,16)$ | $(4,4)$ | $(3,3)$ | $32/233$ |
| $(46,29,4)$ | $(7,8)$ | $(6,7)$ | $34009088/231869247$ |

[ap_covariance.py](ap_covariance.py) uses exact integer and rational arithmetic. It computes the table from conditional counts, checks its mixed differences against independently transformed Walsh coefficients, checks the two-flip identity, and verifies the fitted table. [tree_checks.py](tree_checks.py) also tests the prime-product inequalities on finite moduli. See [the output](gluing-results.txt). These checks illustrate the proof. They do not certify an asymptotic rate.

The array representation is due to Tim Austin and Dmitry Panchenko, [*A hierarchical version of the de Finetti and Aldous-Hoover representations*](https://arxiv.org/abs/1301.1259). The covariance specialization and arithmetic argument here are AI-assisted work for review. No claim about global Langlands reciprocity or integer Collatz trajectories is needed.
