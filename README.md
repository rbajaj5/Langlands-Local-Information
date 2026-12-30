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

## The smallest matrix example

Over $\mathbb F_2$, six of the sixteen two-by-two matrices are invertible. For any fixed middle matrix, each choice of the left one permits six choices of the right one. The right one by itself is uniform over sixteen possibilities. The difference is $\log_2(16/6)=1.415037\ldots$ bits.

| Observable at $p=2$, $n=2$ | Information given the middle |
|---|---:|
| No columns | 0 bits |
| First column | $\log_2(4/3)$ bits |
| Both columns | $\log_2(8/3)$ bits |

The first column must be nonzero. The second must avoid the span of the first. Each extra column contributes one more local factor. At fixed $p$ the conditional mutual information stays positive as $n$ grows, even though the **maximal correlation** of the two ends at each fixed middle tends to zero as $1/(p^n-1)$.

## Where Collatz enters

- **Scalar.** In the [labelled rational-cycle theorem](https://github.com/rbajaj5/collatz-conditional-information/blob/3e839e3e5435898a1f585f49c2a18f327eefff8c/PROOF.md), keeping an exact denominator imposes a unit condition at every prime of $T=P_b$. A local sieve transfers the rank-one formula to these blocks, with a uniform additive $o(1)$ error. The three blocks have to be long. The two ends label 2-adic and 3-adic balls. The shared sieve prime can be 5 or 17. These play different roles.
- **Higher rank.** The determinant test above is a separate model. It can be implemented with an array of independent copies of the fair switch system. The original scalar denominator condition does not require matrix invertibility.
- **Frobenius.** There is also a direct Galois interpretation of the two individual affine Collatz moves. We give explicit primes at moduli 5 and 25 and check the cycle lengths against finite-field factor degrees. A mixed sum of two permutation matrices is a different object.

## Run locally

Use Python 3.10 or later, with the standard library only.

~~~sh
python langcheck.py
python frobenius.py
~~~

The outputs are recorded in [results.txt](results.txt). The tests are finite. The proofs are mathematical arguments for review, written with AI assistance. No Lean build, priority claim or assertion about the integer Collatz conjecture is intended.

## Reading

- Xinwen Zhu, [*Arithmetic and Geometric Langlands Program*](https://arxiv.org/abs/2504.07502), for the larger question of reciprocity.
- Tim Austin, [*Multi-variate correlation and mixtures of product measures*](https://arxiv.org/abs/1809.10272), §4.1, for total and dual total correlation.
- Alain Escassut, [*Survey on the Kakutani problem in p-adic analysis I*](https://sjm.ba/index.php/sjm/article/view/61), §1, for ultrametric disks and Gauss norms.
- Yan Li and Su Hu, [*Gauss sums over some matrix groups*](https://arxiv.org/abs/1105.4513), for the established matrix character sum behind the correlation calculation.
