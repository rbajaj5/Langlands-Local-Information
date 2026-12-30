# Maximal correlation and the Haar comparison

**Status.** Two AI-assisted research arguments for independent review. The [uniform model](../PROOF.md) supplies the finite-field Fourier spectrum. This directory concerns a separate determinant experiment with independent entries. The results make no claim about global reciprocity or about a single Collatz trajectory.

## What to read

1. [Critical correlation theorem](Critical-Correlation.md). Fix the middle matrix, translate and reflect the second end, and condition on an invertible difference. For $p\ge5$ and entrywise relative bias at most $K/n$, the proposed scaled maximal correlation is the largest product of matched scalar densities along a row or column, up to $O_K(n^{-1/2})$. The product uses the geometric mean of the two densities at each position.
2. [Voiculescu–Haar comparison](Haar-Comparison.md). The spectral claims use the first proof's operator bounds. The alternating fourth moment on a single line is independent of those bounds. The comparison rotates the relative basis of the two centered rank-one Gram matrices by an independent complex Haar unitary. Voiculescu's work motivates the question. The random rotation argument is given here.

In the five-element example take $4\mid t$, $n=2^t$ and $s=b+\Omega$. Let $\theta_s$ be the largest fraction of zeros on a row or column of $s$. The proposed formula is

$$
(5^n-1)\rho_s=\exp((3+5\theta_s)/2)+O(n^{-1/2}).
$$

The following comparison uses **only the first $R=(5^n-1)^2/4$ nonconstant singular values** in the determinant model. Scale each by $5^n-1$ before taking the normalized $q$-norm. Use the $R$ singular values of the auxiliary product directly in the Haar model.

| Case | Limiting maximum | Limit of normalized norm at $q=2n$ | Crossing for $q/n$ |
|---|---:|---:|---:|
| All shift entries nonzero | $e^{3/2}$ | 1.274003 | 1.668564 |
| Typical middle, in probability | $e^2$ | 1.957879 | 1.309511 |
| One full row or column of zeros | $e^4$ | 10.920621 | 0.785790 |
| Independent Haar rotation | $e^2$ | 1.497594 | 1.571579 |

At $q/n=1.4$, for instance, the proposed typical normalized norm exceeds one while the Haar limit remains one.

## Audit questions

Please check the arguments in dependency order. For each gap give the first affected formula, the missing hypothesis or a counterexample, and which later statements depend on it.

- **Critical §§3–4.** Are the acceptance and variance comparisons uniform even on rare line events? Check the rank-$r$ minor cover, the Schur product bound and the summation after dividing by the rank-one eigenvalue.
- **Critical §5.** Check the two determining crosses after fixing their intersection. For distinct intersecting rectangles verify the extra support difference away from a common pivot. Check the singleton-to-line operator bound and the use of exact centering for disjoint supports.
- **Critical §6.** Verify that the product of Gram matrices controls the squared norm even though the product need not be self-adjoint. Check that conditioning and removing the constant direction preserve the claimed relative accuracy.
- **Haar §§1–3.** Distinguish the normalized line trace from the full Gram trace. Check the simultaneous choice of the omitted Fourier coordinates, the passage from one norm to an ordered singular-value list, and the change of inner products after conditioning.
- **Haar §§4–5.** Check the complex sphere tail, net cardinality, summability and polar frame displacement. Verify the count of identity slots, the $\ln 5$ term from normalization by $R$, and the transfer of uniform list error when $q$ grows.

## Reproduce

From the repository root, use Python 3.10 or later. The first check uses only the standard library. The other two use NumPy. The committed outputs used Python 3.12.16 and NumPy 2.3.5.

~~~sh
python3 matrix/check_profiles.py
python3 matrix/check_critical.py
python3 matrix/check_haar.py
~~~

| Program and output | What it checks |
|---|---|
| [Profiles](check_profiles.py) · [output](checks.txt) | Exact fourth moments by integer counting, full line words up to length five, numerical crossings and finite diagonal lists. |
| [Determinant](check_critical.py) · [output](critical_checks.txt) | Rectangle counts through size 32, direct $2\times2$ determinant tables over $\mathbb F_5$, centering, singular values and line witnesses. At large sizes the program computes only the line formula. |
| [Haar frame](check_haar.py) · [output](haar-checks.txt) | A seeded complex Gaussian QR sample of the required columns of a Haar unitary. Checks the replacement by an orthogonal frame and the resulting union of lists. |

The frame check uses the diagonal comparison model at $n=3$, $z=1/3$, outside the switch subsequence. It has $R=3844$ and $d=750$. The largest ordered-list change was about $0.4140$, below the loose perturbation bound $16.0706$. This exercises the finite algebra. It does not establish the asymptotic rate. Numerical outputs can vary slightly across linear algebra libraries. None of the finite checks certifies the proofs.
