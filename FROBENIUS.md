# Two Collatz permutations as Frobenius classes

Here is a second, independent local calculation. It uses the two moves in the [finite denominator count](https://github.com/plasma-ai/collatz/blob/71b53079bf1e9524b1e8b6272414136e5109a76c/wiki/research/models_computation/tao_power_rate/exact_cycle_denominators.md). No conditioning or information limit is needed.

For $d>1$ coprime to six, consider the permutations of $\mathbb Z/d$

$$
 A(t)=t/2,\qquad B(t)=(3t+1)/2.
$$

Use the Galois permutation representation on the roots of $X^d-2$. Write them as $\alpha\zeta_d^t$ with $\alpha^d=2$. Every element acts by an affine permutation. In fact the image is the whole affine group. The prime 2 is unramified in the cyclotomic field of odd conductor $d$, so $X^d-2$ is Eisenstein at a prime above 2. Thus the splitting field has degree $d\varphi(d)$, equal to the order of the affine group, and its action is faithful.

For a prime $\ell\nmid 2d$, reduction is separable and arithmetic Frobenius acts on the labels as $t\mapsto\ell t+c$. If $\ell\equiv1/2$ or $3/2\bmod d$, the number $1-\ell$ is a unit. A translation of labels therefore conjugates this action to $A$ or $B$, respectively. Equivalently $A$ fixes 0 and $B$ fixes $-1$. This proves the claim for **every** such prime, without needing an effective prime-distribution estimate.

| Modulus | Move | Prime $\ell$ | Cycle lengths, also degrees of irreducible factors of $X^d-2$ |
|---:|:---:|---:|---|
| 5 | A | 3 | 1, 4 |
| 5 | B | 19 | 1, 2, 2 |
| 25 | A | 13 | 1, 4, 20 |
| 25 | B | 89 | 1, 2, 2, 10, 10 |

The [Artin inverse Euler polynomial definition](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Challenge.lean#L4295-L4314) takes a determinant on inertia invariants. At the primes in the table inertia acts trivially. A cycle of length $h$ contributes $1-X^h$ to that determinant. Inverting Frobenius leaves the cycle lengths unchanged. Thus the two specializations $\det(I-XA)$ and $\det(I-XB)$ really are inverse local polynomials for this permutation representation at the indicated primes.

**What the separate factors miss.** For $d=5$ replace $B$ by $B_0(t)=3t/2$. The permutation $B_0$ is conjugate to $B$, keeping its local polynomial unchanged. Yet $A^2B$ is translation by 2 modulo 5, whereas $A^2B_0$ is the identity. The traces are 0 and 5 respectively. Consequently the coefficient of $x^2y$ in the formal series $\log\det(I-xA-yB)$ differs from that for $B_0$ by 5. To see this, use the degree-three term $-\mathrm{tr}((xA+yB)^3)/3$ and cyclic invariance. Independent knowledge of the two local polynomials cannot recover the joint transfer determinant.

The [verifier](frobenius.py) computes both the permutations and the factor degrees independently. For the second computation, the degree of $\gcd(X^d-2,X^{\ell^k}-X)$ counts all roots in $\mathbb F_{\ell^k}$. Subtract the contributions from proper divisors of $k$ to get the number of roots of exact degree $k$.
