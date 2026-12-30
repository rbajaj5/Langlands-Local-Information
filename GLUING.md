# Can the 2-adic and 3-adic trees share one hierarchy?

**Yes for intersections. No for preserving every original ball on the whole sample.** Three of the four possible pairs of first bits already force a conflict. The distinction matters for [Austin and Panchenko's Theorem 2](https://arxiv.org/pdf/1301.1259#page=3), which represents an exchangeable array indexed by a **product** of trees.

| Requirement | Answer for the labelled exchange family |
|---|---|
| Keep the joint law and every ball as a cluster of one tree | Impossible once three corners of the first split occur |
| Give every word a single nested sequence of joint neighborhoods | Use intersections along a common scale |
| Split a fair depth-$u,v$ grid into pieces on which all balls fit | Exactly $\min(u,v)$ bits of side information suffice and are necessary |
| Turn the normalized acceptance covariance into an ultrametric without changing it | Impossible asymptotically. Its distance in sup norm is at least $1/16-o(1)$ under the stated sieve hypotheses |

[Proof for the acceptance covariance](ACCEPTANCE.md) · [Exact output and witnesses](gluing-results.txt) · [Earlier TC and DTC calculation](AUSTIN.md)

## 1. The two actual ball systems

Work in one labelled exchange family with $s$ switches. In [the scalar construction, §§1 and 3](https://github.com/rbajaj5/collatz-conditional-information/blob/3e839e3e5435898a1f585f49c2a18f327eefff8c/PROOF.md), the starting site is

$$
x(\eta)=\pm Z(\eta)/R,\qquad
Z=z_0+\sum_{i=1}^s w_i\eta_i,\qquad
w_i=L\,2^{a_i}3^{d_i},\quad \eta_i\in\{0,1\}.
$$

The sign and denominator are fixed, $R$ is coprime to six, $a_i$ increases strictly and $d_i$ decreases strictly. For two different words the first differing term alone has the smallest 2-adic valuation, and the last differing term alone has the smallest 3-adic valuation. Thus the two trees read the bits in opposite orders. Both branch in **two** at each available split. The prime 3 determines distances, while the switches determine branching.

Write $X=(\eta_1,\ldots,\eta_u)$ and $Y=(\eta_s,\ldots,\eta_{s-v+1})$. At first take $u+v\le s$. A local ball fixes a prefix of one of these labels. A hierarchy is a family of sets in which any two sets are nested or disjoint, also called a laminar family. On a finite set, adding the root and singletons and ordering by inclusion realizes any such family as clusters of a rooted tree.

**Obstruction.** Consider three words with first label bits $00,01,10$ respectively. The 2-adic zero ball contains the first two and the 3-adic zero ball contains the first and third. They cross. In fact the four first-split cells each have probability $(1+o(1))/4$ under exact-denominator conditioning, by the local sieve below. No choice of branch lengths repairs a crossing.

**Positive construction.** Put $d(x,y)=\max(|x-y|_2,|x-y|_3)$. Applying the strong triangle inequality in both coordinates shows that $d$ is ultrametric. A closed ball of radius $r$ is the intersection of the two local radius-$r$ balls. For $0<r\le1$ these impose congruences of precisions $\lceil-\log_2 r\rceil$ and $\lceil-\log_3 r\rceil$ respectively, which combine by the Chinese remainder theorem. More generally, follow any path of nondecreasing pairs of precisions. This retains every word. An individual local ball can become a union of clusters. The entire grid of intersections, before choosing a path, has only a partial order.

## 2. The exact cost of retaining both families

**Finite theorem.** On a complete binary grid of depths $u,v$, at most $2^{\max(u,v)}$ different leaf pairs can be kept if all the restricted local balls must be clusters. This bound is sharp.

**Proof.** Induct on $u+v$. At depth zero on either side the claim is immediate. If a first bit is constant, drop it and use induction. Otherwise both first partitions split. Three occupied quadrants would give the crossing in §1, so precisely two opposite quadrants occur. Recurse inside each with depths $u-1,v-1$. The sum of the two bounds is $2^{\max(u,v)}$.

For equality set $h=\min(u,v)$ and fix the bitwise mask

$$
J=X_{1:h}\oplus Y_{1:h}.
$$

Within a fixed mask, the first $h$ levels agree up to a relabelling and only the longer label has further levels. Each mask keeps $2^{\max(u,v)}$ pairs. Fixed masks are convenient constructions. In general the bit flip at each split may depend on the preceding bits. If both projections must cover all leaves, the two length-$h$ prefixes must be related by a rooted binary tree automorphism, by the same induction. Conversely every such automorphism gives a compatible support with full projections.

**Information cost.** If $X,Y$ are independent uniform labels, let $J'$ be any side information, possibly randomized, for which almost every conditional support is compatible. Then

$$
H(X,Y\mid J')\le\max(u,v),\qquad I((X,Y);J')\ge h.
$$

The mask $J$ attains equality. Each pair among $X,Y,J$ is independent, since either uniform prefix hides the other. The full entropy equals $u+v$, so in [Austin's notation](AUSTIN.md),

$$
I(X;Y\mid J)=h,\qquad \mathrm{TC}(X,Y,J)=h,\qquad
\mathrm{DTC}(X,Y,J)=2h.
$$

For $h>0$ the conditional maximal correlation is one at each fixed mask because the ends now share a nonconstant bit up to a known flip. This side label is constructed from the two ends. It has a different role from the actual middle switches.

## 3. Consequences for the arithmetic law

Let $f$ indicate $\gcd(Z,T)=1$. Keep fair words with $f=1$, and put $\mu=\Pr_{\mathrm{fair}}(f=1)$. The asymptotic input here and in the [covariance note](ACCEPTANCE.md) is the [uniform local sieve, §5](https://github.com/rbajaj5/collatz-conditional-information/blob/3e839e3e5435898a1f585f49c2a18f327eefff8c/PROOF.md#5-local-sieve-with-prescribed-residues). In that family $s\asymp m$ and an interval of length $a$ is long if $a/(\ln m\,\ln\ln m)\to\infty$.

**Separated ends.** With a long middle of length $s-u-v$, each exterior pair has accepted probability $(1+o(1))2^{-u-v}$ uniformly, by Bayes' rule. Thus the maximum compatible mass is $(1+o(1))2^{-h}$. The minimum information cost is $h+o(1)$ bits, since uniform relative error implies $H(X,Y)=u+v+o(1)$, and the mask always costs at most $h$. The same uniform comparison gives the three mask identities above up to additive $o(1)$.

**Revealing the actual middle.** If both ends and the middle are long, at every fixed middle string $b$ the accepted pairs are uniform on $(1+o(1))2^{u+v}\varphi(T)/T$ possibilities. Their entropy is $u+v-\log_2(T/\varphi(T))+o(1)$. A further side label making the supports compatible must still supply at least

$$
h-\log_2(T/\varphi(T))-o(1)
$$

bits about the two ends at that $b$. The subtracted term is $O(\ln\ln m)$ by the sieve. The dependence from knowing the middle is insufficient to align the two trees.

**Full depths, including overlapping bits.** Let $q=\lfloor s/2\rfloor$. For an upper bound project to the first $q$ levels of each tree. At most $2^q$ exterior pairs remain and each admits at most $2^{s-2q}$ completions. This gives $2^{\lceil s/2\rceil}$ words. Fixing the paired XOR mask on these disjoint halves attains that bound in the fair cube. At odd length the central bit is then a common next split. All deeper restricted balls are singletons.

On any nonempty accepted subset of density $\mu$, at least one of the $2^q$ masks retains its average share. If $M$ denotes the largest compatible fraction of accepted words,

$$
2^{-q}\le M\le \min(1,2^{-q}/\mu).
$$

In the critical family $\log_2 M=-s/2+O(\ln\ln m)$. The same support-entropy argument puts the minimum side information between $q+\log_2\mu$ and $q$ bits.

## 4. Why averaging is worse than intersecting

Take three independent fair samples on the complete grid. At a given end, unless all three labels agree, the first split separating them picks one uniquely closest pair, uniformly among the three pairs. The two choices are independent. For any positive weighted sum of strictly increasing functions of the two common-prefix lengths, the ultrametric similarity inequality fails precisely when both choices exist and disagree. The failure probability is

$$
\frac23(1-4^{-u})(1-4^{-v}).
$$

Indeed two different choices produce a unique smallest similarity. The formula gives $3/8$ for the first splits and tends to $2/3$ as both depths grow. Uniform relative comparison for three exterior pairs transfers the formula up to $o(1)$ with a long middle. For the two full trees the limiting probability is also $2/3$. Truncate both at any growing depths leaving a long middle. With probability $1-o(1)$ each closest pair has already been decided. Taking the minimum of the two increasing similarities instead gives an ultrametric similarity on every triple.

## 5. Reproducible checks

| $(m,\ell,b)$ | Switches | Accepted | Largest fixed mask group | Largest compatible subset | Full cube bound |
|---|---:|---:|---:|---:|---:|
| $(27,17,16)$ | 8 | 233 | 16 | 16 | 16 |
| $(46,29,4)$ | 15 | 22,431 | 194 | 240 | 256 |

The larger example shows the benefit of adapting the flips to the branch. The exact recursion also allows a constant endpoint. With the exterior fixed, either freeze one endpoint at 0 or 1, or match the two endpoint bits by a fixed flip and sum the two child optima. These six choices exhaust the proof of §2. At most one free bit remains in each base case. Memoizing all fixed exteriors takes $O(s2^s)$ states.

Run with Python 3.10 or later and no third-party packages.

~~~sh
python tree_checks.py
python ball_packing.py
python ap_covariance.py
~~~

[tree_checks.py](tree_checks.py) tests all 65,536 supports on a four-by-four grid, the masks and the triple counts. [ball_packing.py](ball_packing.py) cross-checks the recursion against brute force on all supports through three switches, reconstructs witnesses and tests their restricted balls directly. [switch_cases.py](switch_cases.py) rebuilds the arithmetic from parity words as in the [scalar verifier](https://github.com/rbajaj5/collatz-conditional-information/blob/3e839e3e5435898a1f585f49c2a18f327eefff8c/verify.py). [ap_covariance.py](ap_covariance.py) tests the separate [covariance theorem](ACCEPTANCE.md). See [gluing-results.txt](gluing-results.txt) for the retained masks and exact counts.

These are AI-assisted research arguments for review in a labelled rational-cycle family. Their arithmetic asymptotics use the cited sieve. The finite hierarchy theorems are independent of any Langlands reciprocity assertion.
