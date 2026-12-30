# Langlands local factors and conditional information

A finite calculation with a precise link to the definitions in [constantterm/gln](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Challenge.lean#L8104-L8115). **Can every pair be independent, while revealing a third variable leaves a measurable dependence?** Yes. Here the number of bits is the logarithm of a local L-value.

Take three independent uniform $n\times n$ matrices $A,B,C$ over $\mathbb F_p$. Keep just those triples for which $A+B+C$ is invertible. Under this new law, for every $b$,

$$
 I(A;C)=0,\qquad
 I(A;C\mid B=b)=\sum_{j=1}^n-\log_2(1-p^{-j})
              =\log_2 L_p(1,V_n).
$$

Here $V_n$ is an explicit unramified sum of $n$ characters. For $n>1$ it is reducible. The proof uses the **definition** of the local factor. It requires no global reciprocity theorem and makes no assessment of the full Lean development.

[Proof and exact source lines](PROOF.md) · [Collatz permutations as Frobenius classes](FROBENIUS.md) · [Verifier](langcheck.py) · [Output](results.txt)

## What changes when the matrix size grows with the switch blocks?

[Matrix proofs and audit guide](matrix/README.md) · [Critical correlation](matrix/Critical-Correlation.md) · [Voiculescu–Haar comparison](matrix/Haar-Comparison.md)

In the independent determinant experiment, entry biases of order $1/n$ can change maximal correlation by a constant factor. The proposed leading term comes from the best matched row or column of the two end laws after fixing the middle matrix. In the five-element example, the minimum, typical and maximum limits of $(5^n-1)\rho$ are $e^{3/2}$, $e^2$ and $e^4$.

A Haar rotation of the relative Fourier basis also gives $e^2$ at the top. The proposed normalized singular-value moments distinguish the two models when the moment order grows with $n$. Both arguments are open for review. The [finite checks](matrix/README.md#reproduce) include optional NumPy calculations.

## Does the Collatz totient ratio tend to zero?

**No.** For every coprime positive pair $\ell,m$ and power of two $b$, the geometric sum $P_b=(3^{b\ell}-2^{bm})/(3^\ell-2^m)$ satisfies

$$
\frac{\varphi(P_b)}{P_b}>\frac1{1000}.
$$

[Proof and analytic inputs](TOTIENT.md) · [Verifier](totient_checks.py) · [Certified examples](totient-results.txt)

The proof uses complete splitting in number fields and an upper bound sieve. The zero-free half-plane of Cureton and Thorner suffices for a uniform positive lower bound. The explicit constant uses the stronger Dedekind ERH result and Grenié–Molteni's prime ideal estimate. The [note](TOTIENT.md) separates these inputs from the finite checks.

## Does the ratio itself oscillate?

**Update for $\log_3 2$.** Across the first 65,536 convergents, all 128 disjoint blocks of 512 columns contain a value below $0.589$ and a value above $0.609$. The full prefix has at least 89 values above $0.631$, and index 48176 is below $0.543$. These finite bounds hold for every choice of powers of two $b_i\ge256$ without a uniform prime-tail assumption. The [new recurrence test](RETURN.md) allows the digit pattern to change. The [squarefree alternative](RAYS.md) tests one convergent at a time. Neither establishes infinite recurrence for this slope.

**Simultaneous returns.** The first 31,867,017 digits of $\log_3 2$ [force a return through 17](FORCING.md) from every starting frame of determinant $\pm1$. Among [67,108,864 certified convergents](THRESHOLD.md), four return through 19 and none through 23. At cutoff 19 three more large digits fail the exact threshold. [A counterexample](ALMOST.md) misses by just one infinitely often in every row at every cutoff from 23 onward. The [equivalent two-denominator test](MEDIANT.md) eliminates the large next digit from the [original criterion](ULTRAFILTER.md). The [metric theorem and counterexamples](BINARY.md) explain why the infinite case for this particular slope remains open. A [2-adic obstruction](PADE.md) rules out a family of direct Padé constructions.

**Can the auxiliary digits force a pass from every starting state?** [One forbidden line per prime](COVER.md) proves this separately for each of the four directions through 17. For $(5,3)$ a selection of 21 positions suffices. Through 19 each stream has at most six eligible positions in the sample, below the universal lower bound of 17, even though the actual state gives four returns in total. [Event counts and witnesses](cover-results.txt) · [Verifier](ray_cover.py)

**When can digit counts force a return?** [Cancellation and inversion](CANCELLATION.md) recover all four returns through 19 from counts on related slopes, even though the signed counts sum to zero. A four-vertex clique forces a return through 5 using only the intervening digits and four large partial quotients. The note also gives an exact common-denominator test and a sufficient condition involving one fixed prime at a time. Unbounded depth for $\log_3 2$ remains unproved here. [Finite counts](divisor-results.txt) · [Tests](test_divisor_sieve.py)

**What would force one ray?** If arbitrarily long copies of the tail starting at $a_5$ occur after a 1, [matrix cancellation](PREFIX.md) forces the $(3,5)$ ray at every depth. The [overlap bound and exact arithmetic test](LOG_RETURN.md) leave that hypothesis open. [Largest gaps of powers of two](THREE_GAPS.md) give an equivalent test. [A one-digit change](MARKER.md) can reverse the answer while preserving all modular copy tests. The [four fixed slopes](CUSPS.md) give exact tests, and an [adjacent-denominator criterion](ADJACENT.md) removes one sign from the auxiliary search. [Shifted Padé approximants](SHIFTED_PADE.md) meet every residue condition, with a proved obstruction at low orders.

The [weaker test](OMISSIONS.md) allows missing primes. For a [larger family of approximants](BOX.md) prescribed recurrence and separated totient ratios follow unconditionally.

[Integer output](return-results.txt) · [Sharper prime estimate](TAIL.md) · [Shorter words and C17 verifier](PROJECTIVE.md) · [Squarefree checks](rays-results.txt)

[Block estimates and Sobolev test](OSCILLATION.md) · [Prime bounds](order_tail.py) · [Convergents](oscillation.py) · [Output](oscillation-results.txt)

For $\log_3 2$, each of four consecutive blocks of 3,000 convergents (indices 513 through 12512) contains ratios at most $0.57$ and ratios above $0.58$. This holds for every power of two $b\ge256$. The proof controls repeated prime divisors using determinants of convergents. A weighted oscillatory integral measures the separation of the full products.

For almost every irrational slope in $(0,1)$, values at most $0.57$ and above $0.70$ both occur with positive lower density. **The infinite question for $\log_3 2$ remains unresolved here.** The [Hausdorff dimension proof](RECURRENCE.md#2-a-smaller-exceptional-set) shows that the exceptional slopes have dimension strictly below one.

The [Fibonacci criterion](RECURRENCE.md#3-a-finite-word-sufficient-for-a-separation) gives a sufficient condition under an explicit uniform prime-tail estimate. Every run of 1,020 consecutive continued-fraction digits equal to 1 forces values on both sides of $0.643$. Infinitely many such runs would imply oscillation. For $\log_3 2$, the longest runs among the first 12,512 digits have length eight.

[Audit and indexing correction](RECURRENCE.md#1-audit-findings) · [Fibonacci verifier](fibonacci_runs.py) · [Output](recurrence-results.txt)

## What happens when each of the s Collatz switches is redrawn with probability c/s?

[Critical correlation curve](CRITICAL.md) · [When a common limit exists](CONVERGENCE.md) · [Verifier](critical_profile.py) · [Output](critical-results.txt)

In the labelled rational-cycle model, the number of actual bit changes approaches a Poisson law of mean $c/2$. The chance of no changes tends to $e^{-c/2}$. A nonempty set of changes can still preserve correlations through the primes of the denominator sieve. We give the limiting mixture of exponentials on every subsequence with stabilized arithmetic data.

Across **all consecutive convergents** of $\log_3 2$, the [uniform bound](TOTIENT.md) and [eight-prime certificate](CONVERGENCE.md) now rule out a common limiting curve. No probability mass escapes to large moduli. A selected sequence has a limiting curve precisely when, for every fixed prime $p$, membership $p\mid P_b$ eventually stabilizes.

## How fast does the acceptance decision lose correlation?

[Two friendly proofs of the Poissonized DTC identity](POISSON.md) · [Verifier](poisson_dtc.py) · [Output](poisson-results.txt)

Redraw one uniformly chosen bit at each ring of a rate-one Poisson clock. For a nonconstant Boolean rule on the fair cube, let $C(t)$ be the stationary acceptance autocorrelation, $\mu$ the acceptance probability, and $Y$ a uniform accepted word of length $s$. With dual total correlation (DTC) measured in bits,

$$
-C'(0)=\frac{\mathrm{DTC}(Y)-\log_2\mu}{2s(1-\mu)}.
$$

Counting forced bits and following Walsh characters give the same initial rate. Two three-bit examples show why the rate leaves the rest of the curve undetermined. The note also explains when the number of changed bits has a Poisson approximation and when Berry–Esseen gives a normal approximation.

## Can the 2-adic and 3-adic trees share a hierarchy?

[Read the gluing proof](GLUING.md) · [Check the Austin–Panchenko covariance argument](ACCEPTANCE.md) · [See exact outputs and witnesses](gluing-results.txt)

In the labelled rational-cycle model, the two trees read a switch word in opposite directions. Intersecting balls at a common scale gives one hierarchy on all words. Keeping **each original ball** as a cluster is stricter. In the 15-switch example, the largest subset on which that works has **240 of 22,431** accepted words.

On a full grid of independent fair binary labels of depths $u,v$, exactly $\min(u,v)$ bits of side information suffice to split the grid into compatible groups. For a separate experiment on the accept/reject decisions before filtering, we derive the exact uniform distance of their normalized covariance from the nearest ultrametric similarity. Under the local sieve hypotheses this distance is at least $1/16-o(1)$ in the critical family.

## The smallest matrix example

Over $\mathbb F_2$, six of the sixteen two-by-two matrices are invertible. For any fixed middle matrix, each choice of the left one permits six choices of the right one. The right one by itself is uniform over sixteen possibilities. The difference is $\log_2(16/6)=1.415037\ldots$ bits.

| Observable at $p=2$, $n=2$ | Information given the middle |
|---|---:|
| No columns | 0 bits |
| First column | $\log_2(4/3)$ bits |
| Both columns | $\log_2(8/3)$ bits |

The first column of $A+B+C$ must be nonzero. The second must avoid the span of the first. Each extra column contributes one more local factor. At fixed $p$ the conditional mutual information stays positive as $n$ grows, even though the **maximal correlation** of the two ends at each fixed middle tends to zero as $1/(p^n-1)$.

## Why small maximal correlation can coexist with strong dependence

[Read the proof using Tim Austin's TC and DTC framework](AUSTIN.md) · [See the finite checks](austin-results.txt)

Let $D_n=\log_2 L_p(1,V_n)$. For the accepted triple the total correlation is $D_n$ and the dual total correlation is $2D_n$. This attains equality in [Austin's Lemma 4.13](https://arxiv.org/pdf/1809.10272v4#page=21). At fixed $B=b$, the two remaining variables have TC and DTC both equal to $D_n$.

At a fixed middle, maximal correlation measures the largest nonconstant singular value of conditional expectation between the ends. In this model the **sum of squares of all nonconstant singular values** is $2^{D_n}-1$. At $p=2,n=3$ the largest singular value is just $1/7$, yet 49 rank-one frequencies each contribute $1/49$ to the sum. More generally the contribution from rank $r$ is exactly $L_p(1,V_r)-L_p(1,V_{r-1})$, with the rank-zero local value set to one.

The choice of coordinates matters. Over $\mathbb F_2$, each column shares exactly one bit with all the other columns combined. Its maximal correlation with them is $1/\sqrt{2^n-1}$. So the same triple, viewed as $3n$ columns, has DTC equal to $3n-D_n$ bits even as every column's maximal correlation with the rest vanishes.

## Where Collatz enters

- **Scalar.** In the [labelled rational-cycle theorem](https://github.com/rbajaj5/collatz-conditional-information/blob/3e839e3e5435898a1f585f49c2a18f327eefff8c/PROOF.md), keeping an exact denominator imposes a unit condition at every prime of $T=P_b$. A local sieve transfers the rank-one formula to these blocks, with a uniform additive $o(1)$ error. The three blocks have to be long. The two ends label 2-adic and 3-adic balls. The shared sieve prime can be 5 or 17. These play different roles.
- **Higher rank.** The determinant test above is a separate model. It can be implemented with an array of independent copies of the fair switch system. The original scalar denominator condition does not require matrix invertibility.
- **Frobenius.** There is also a direct Galois interpretation of the two individual affine Collatz moves. We give explicit primes at moduli 5 and 25 and check the cycle lengths against finite-field factor degrees. A mixed sum of two permutation matrices is a different object.

## Run locally

The commands below use Python 3.10 or later and the standard library. The [matrix checks](matrix/README.md#reproduce) list their dependencies separately.

~~~sh
python langcheck.py
python frobenius.py
python spectrum.py
python coordinates.py
python tree_checks.py
python ball_packing.py
python ap_covariance.py
python poisson_dtc.py
python critical_profile.py
python totient_checks.py
python order_tail.py
python oscillation.py
python fibonacci_runs.py
~~~

The first two outputs are in [results.txt](results.txt), the next two in [austin-results.txt](austin-results.txt), the three tree checks in [gluing-results.txt](gluing-results.txt), the DTC checks in [poisson-results.txt](poisson-results.txt), the critical profile in [critical-results.txt](critical-results.txt), the totient checks in [totient-results.txt](totient-results.txt), the prime and block checks in [oscillation-results.txt](oscillation-results.txt) and the Fibonacci checks in [recurrence-results.txt](recurrence-results.txt). The tests are finite. The proofs are mathematical arguments for review, written with AI assistance. No Lean build, priority claim or assertion about the integer Collatz conjecture is intended.

## Reading

- Xinwen Zhu, [*Arithmetic and Geometric Langlands Program*](https://arxiv.org/abs/2504.07502), for the larger question of reciprocity.
- Tim Austin, [*Multi-variate correlation and mixtures of product measures*](https://arxiv.org/abs/1809.10272), §§4 and 8, for total and dual total correlation and examples of laws close to products.
- Tim Austin and Dmitry Panchenko, [*A hierarchical version of the de Finetti and Aldous-Hoover representations*](https://arxiv.org/abs/1301.1259), Theorem 2, for arrays indexed by a product of trees.
- Alain Escassut, [*Survey on the Kakutani problem in p-adic analysis I*](https://sjm.ba/index.php/sjm/article/view/61), §1, for ultrametric disks and Gauss norms.
- Yan Li and Su Hu, [*Gauss sums over some matrix groups*](https://arxiv.org/abs/1105.4513), for the established matrix character sum behind the correlation calculation.
