# Voiculescu–Haar comparison for the critical determinant model

**Proposed comparison for review.** The spectral conclusions below use the centered Gram and higher-rank estimates in [the critical correlation proof](Critical-Correlation.md), §§4–6. The alternating-moment calculation in §1 is independent of those estimates. This is a proposed extension of the local experiment. The Haar comparison is an auxiliary complex matrix model.

The name refers to the motivation for this comparison. Voiculescu's [Limit laws for random matrices and free products](https://doi.org/10.1007/BF01245072) motivates testing mixed moments. [Collins and Male](https://arxiv.org/abs/1105.4345) study the stronger setting that includes polynomial norms. Here normalized traces of the rank-one Grams see a scalar limit, but their norms retain exceptional directions. We therefore prove the Haar comparison directly. We use no assertion of strong asymptotic freeness for the determinant model.

## 1. A direct test on a row of the middle matrix

Use the five-element example at $n=2^t$, $4\mid t$, so the entry bias parameter is $z=1/n$. Write $s=b+\Omega$. On one line (a row or column) let $k$ be the number of zero shifts. On uniform words $u\in\mathbb F_5^n$ put

$$
 U_i=5\,1_{\{u_i=0\}}-1,\qquad V_i=5\,1_{\{u_i=-s_i\}}-1.
$$

The line densities at the two ends, after reflection and translation of the second end, are $f=\prod_i(1+U_i/n)$ and $g=\prod_i(1+V_i/n)$. In the common line Fourier basis their multiplication operators are still simultaneously diagonalizable. Use normalized line trace $\tau=5^{-n}\mathrm{Tr}$. The centered score operators $X=n^{-1/2}\sum_i U_i$ and $Y=n^{-1/2}\sum_i V_i$ have variance 4 and covariance $5k/n-1$. These are $\sqrt n\log f$ and $\sqrt n\log g$ up to a uniform $O(n^{-1/2})$ error by Taylor expansion.

Since $X,Y$ commute, $\tau(XYXY)=\tau(X^2Y^2)$. Expanding over independent positions gives exactly

$$
 \boxed{\displaystyle
 \tau(XYXY)=16+2(5k/n-1)^2+\frac{4k-11(n-k)}{n^2}.}
$$

The three pairings give the first two terms. For a single position subtract $16+2(\mathbb E U_iV_i)^2$ from $\mathbb E U_i^2V_i^2$. The latter is 52 at a shared peak and 7 at distinct peaks, giving corrections $4,-11$. In particular for $k/n\to1/5$ the covariance tends to **zero** and the alternating moment tends to **16**. Freeness of centered variables would force a zero alternating moment. The line scores have a classical bivariate Gaussian limit by the bounded triangular-array CLT, with moment convergence by the same index pairing argument. This test concerns line fluctuations. On the full rank-one space the unscaled normalized trace limit is degenerate.

## 2. A simultaneous approximation of both Gram matrices

Let $R=(5^n-1)^2/4$ count rank-one frequency matrices (factor a matrix as $uv^\top$ and divide by the four common rescalings). Let $G_f,G_g$ be the centered rank-one character Grams under the two pre-test end laws. Here $f,g$ in subscripts refer to the respective full end densities, with $f_L,g_L$ their line densities. In one common basis, up to operator norm $O(n^{-1/2})$, the pair equals

$$
 D_f=\left(\bigoplus_L \mathrm{diag}_{u\in\mathbb F_5^n} f_L(u)\right)\oplus I_{R-d},
 \qquad
 D_g=\left(\bigoplus_L \mathrm{diag}_{u\in\mathbb F_5^n} g_L(u)\right)\oplus I_{R-d},
 \qquad d=2n5^n.
$$

To verify this, start with (2) of the companion proof. Each line block there omits its constant and $4n$ one-coordinate frequencies. Supply those slots from the identity summand, disjointly for each line, possible since $R>d$ eventually. That proof bounds the omitted-to-retained coupling by $O(n^{-1/2})$. On the omitted subspace the constant-to-singleton coupling has norm at most $\sqrt n\,\varepsilon$. The diagonal singleton blocks differ from identity by at most $\varepsilon$ and distinct singleton blocks have norm at most $\varepsilon^2$ by independence. Thus the omitted compression differs from identity by $O(n^{-1/2})$. The same line Fourier transformation diagonalizes both restored operators. This proves the claimed common approximation. All spectra stay in a compact subinterval of $(0,\infty)$ since the scalar products of densities on a line are bounded above and below uniformly for large $n$.

Consequently every fixed normalized joint polynomial trace tends to its evaluation at $(1,1)$, since $d/R\to0$. Yet $\|G_f\|,\|G_g\|\to e^4$. For example the norm of $G_f-I$ tends to $e^4-1$ while all its fixed positive even normalized moments tend to zero. The scalar trace law is insufficient to recover these norms.

## 3. Which singular values correspond to the determinant experiment?

Let $a_1\ge\cdots\ge a_R$ be the first $R$ nonconstant singular values of the actual accepted joint table divided by the square roots of its two marginals, each singular value scaled by $5^n-1$. In particular $a_1=(5^n-1)\rho_s$. Up to uniform additive $O(n^{-1/2})$, this ordered list consists of the sorted values

$$
 \big\{\sqrt{f_L(u)g_L(u)}: L,\ u\in\mathbb F_5^n\big\}
 \quad\text{and}\quad R-d\ \text{copies of }1. \tag{1}
$$

Here are details of the transfer. On the two pre-test mean-zero spaces, the scaled accepted covariance bilinear form differs in operator norm from minus the product of the centered character synthesis maps $U_f U_g^*$ by $O(n^{-1})$. Indeed, as in §§4 and 6 of the companion proof, the rank-one multiplier after scaling is $-1$, the higher-rank remainder is $o(n^{-1})$, the acceptance normalization changes the factor by $1+O(n^{-1})$, and the product of the two post-test means costs $O((5^n-1)^{-1})$ after scaling. The accepted variance forms on these spaces are $I+O(n^{-1})$ in norm by the pointwise marginal estimates. Applying their inverse square roots gives the actual nonconstant singular values because subtracting the accepted mean identifies each pre-test centered space isometrically in this variance metric with its accepted centered space.

By polar decomposition the nonzero singular values of $U_f U_g^*$ equal those of $G_f^{1/2}G_g^{1/2}$. Positive square roots are norm Lipschitz on our common interval bounded away from zero. For example $S=\sqrt A-\sqrt B$ solves $\sqrt A\,S+S\sqrt B=A-B$, giving the bound by integrating $e^{-t\sqrt A}(A-B)e^{-t\sqrt B}$ over $t\ge0$. Thus §2 and the singular-value perturbation bound give (1). Only the first $R$ nonconstant values are used in the following normalized moments.

## 4. A Voiculescu-style experiment with a random relative basis

In the rank-one problem insert an independent Haar unitary $W$ of dimension $R$ and take the singular values of $G_f^{1/2} W G_g^{1/2}$. This randomizes the relative basis. It is a comparison experiment and does not change the definition of the actual determinant test.

Almost surely the resulting list, sorted, is within $O(n^{-1/2})$ uniformly of

$$
 \{\sqrt{f_L(u)}:L,u\}\ \uplus\ \{\sqrt{g_L(u)}:L,u\}
 \quad\text{and}\quad R-2d\ \text{copies of }1. \tag{2}
$$

Indeed replace both Grams by §2 and multiply on the right by $W^*$. Let $J$ embed the $d$ exceptional slots and let $P=JJ^*$. Then $\|P W J\|=O(\sqrt{d/R})$ almost surely eventually. For unit vectors in two fixed $d$-spaces a Haar matrix coefficient has tail $(1-t^2)^{R-1}$ for modulus exceeding $t$ by the uniform complex sphere law (normalize independent complex Gaussians). Two $1/4$-nets of size at most $9^{2d}$ each, by volume packing, control the norm within a factor two. The union bound at $t=4\sqrt{d/R}$ is summable. No independence across sizes is needed.

Replace $WJ$ by the orthonormalized frame $(I-P)WJ[J^*W^*(I-P)WJ]^{-1/2}$. This costs $O(\sqrt{d/R})$ in norm, hence the same order in the bounded exceptional part of the conjugated square root. The two exceptional parts now act on orthogonal spaces. Indeed for $Q=WJ$ and $\eta=\|PQ\|$, the squared singular values of $(I-P)Q$ are in $[1-\eta^2,1]$. Its polar frame differs from $Q$ by at most $\eta+1-\sqrt{1-\eta^2}$. For either frame $V$ the rotated second factor has the form $I+V T V^*$ with $T$ the diagonal exceptional square roots minus one. Replacing $V$ changes this factor by at most $2\|T\|$ times the frame displacement. The first factor is uniformly bounded. With orthogonal frames their product gives exactly the multiset (2). In particular the Haar edge tends to $e^2$ for **every** shift. The typical arithmetic case has the same limiting maximum. Section 5 distinguishes their growing moments.

## 5. Moments whose order grows with dimension

Define $H_n(q)=(R^{-1}\sum_{j=1}^R a_j^q)^{1/q}$ with the actual scaled list or the Haar list. Suppose $q/n\to\alpha>0$ and let $\theta$ be the limit of the maximum fraction of zero shifts on any line. Put

$$
 A(\alpha)=\frac{e^{4\alpha}+4e^{-\alpha}}5,\qquad
 B(\alpha)=\frac{2e^{3\alpha/2}+3e^{-\alpha}}5.
$$

Then

$$
 \boxed{\displaystyle \lim H_n(q)=
 \exp\left(\frac{[\Psi(\alpha)-\ln 5]_+}{\alpha}\right),\qquad
 \Psi(\alpha)=
 \begin{cases}
 \theta\ln A(\alpha)+(1-\theta)\ln B(\alpha)&\text{actual},\\
 \ln A(\alpha/2)&\text{Haar}.
 \end{cases}}
$$

Here $[x]_+=\max(x,0)$. For the actual typical middle the limit holds in probability with $\theta=1/5$ by the concentration argument of the companion proof.

**Derivation.** Normalized $q$-norms for $q\ge1$ change by at most the uniform additive error of (1) or (2), even when $q$ grows. In (1), summing over uniform words factorizes. At a shared peak the limiting scalar mean of $(f_i g_i)^{q/2}$ is $A(\alpha)$. At distinct peaks it is $B(\alpha)$. Since $5(A-B)=(e^{2\alpha}-e^{-\alpha/2})^2$, the line having the largest zero fraction dominates on the exponential scale. The $2n$ lines contribute a subexponential counting factor. Each line contains $5^n$ slots out of $R$, costing $\ln5$ per coordinate. The identity slots give the positive part. For (2) the scalar factors are $f_i^{q/2}$ or $g_i^{q/2}$ and have limiting mean $A(\alpha/2)$. These arguments also prove $H_n(q)\to1$ for any fixed $q\ge1$ by boundedness and $d/R\to0$.

Each function $\Psi$ starts with zero value and derivative and is strictly convex and unbounded for positive $\alpha$ (log moment generating functions of nonconstant centered laws). Thus there is a unique crossing $\Psi(\alpha_*)=\ln5$. Below it the limit is one.

| Model | $\alpha_*$ | Limit at $q=2n$ | Largest scaled singular value, limit |
|---|---:|---:|---:|
| No zero shifts | 1.668564 | 1.274003 | $e^{3/2}$ |
| Typical middle | 1.309511 | 1.957879 | $e^2$ |
| One all-zero line | 0.785790 | 10.920621 | $e^4$ |
| Haar comparison | 1.571579 | 1.497594 | $e^2$ |

For every $\alpha$ strictly between the typical and Haar crossings, the typical arithmetic list has limiting normalized $q$-norm strictly above one while the Haar list still has limit one. This distinguishes the two even though their fixed-order normalized moments and limiting maxima agree.

## Verification and scope

Run `python3 check_profiles.py` with Python 3.10+ and the standard library. The verifier counts the score mixed moment by exact integer dynamic programming, enumerates the scalar line products through length five, and compares finite diagonal-list moments to the proposed limits. It does not simulate large Haar matrices or enumerate large accepted kernels. For direct small determinant checks run `python3 check_critical.py` with NumPy. For a seeded finite check of §4 run `python3 check_haar.py`. It uses the diagonal model at $n=3$ with $z=1/3$ to test the frame replacement. This size is outside the switch subsequence. See the [audit guide and logs](README.md). The spectral extension has not been independently refereed.
