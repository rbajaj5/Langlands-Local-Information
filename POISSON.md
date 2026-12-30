# Two friendly proofs of the Poissonized DTC identity

How quickly does an accept/reject decision forget its initial value when we redraw one random bit at a time? Its **initial rate of correlation loss** can be read off from the entropy of the accepted words. The formula works for every nonconstant Boolean rule on a fair cube.

[Exact checks](poisson_dtc.py) · [Recorded results](poisson-results.txt) · [The arithmetic example](ACCEPTANCE.md) · [Austin's framework](AUSTIN.md)

## The identity

Let $E$ be a nonempty proper subset of the $s$-bit cube, $f=1_E$, and $\mu=|E|/2^s$. We use two laws.

* Start $X_0$ uniformly on the **whole cube**. Give each bit an independent Poisson clock of rate $1/s$. At each ring redraw that bit from a fresh fair coin, even if the value stays the same. The total rate is one. The uniform law is stationary.
* Let $Y$ be uniform on **accepted words**, equivalently the law of $X_0$ given acceptance. Use this law for entropy, measured in bits.

Write $Y_{-j}$ for all bits except $j$. Define the correlation $C$ and the dual total correlation (DTC) by

$$
C(t)=\operatorname{Corr}(f(X_0),f(X_t)),\qquad
\operatorname{DTC}(Y)=H(Y)-\sum_{j=1}^s H(Y_j\mid Y_{-j}).
$$

The latter is [Austin's Definition 4.2](https://arxiv.org/pdf/1809.10272#page=15). With a right derivative at zero,

$$
\boxed{\displaystyle
-C'(0)=\frac{\operatorname{DTC}(Y)-\log_2\mu}{2s(1-\mu)}.}
$$

**The shared counting fact.** Call bit $j$ forced at an accepted word if changing just that bit would reject it. Let $F_j$ be its probability of being forced under $Y$. Given the other bits there are either one or two accepted completions. Their conditional entropy is respectively zero or one bit. Since $H(Y)=s+\log_2\mu$,

$$
\operatorname{DTC}(Y)-\log_2\mu
=s-\sum_j(1-F_j)=\sum_j F_j.
$$

## Proof 1. Listen for the first ring

Stationarity gives

$$
C(t)=\frac{\Pr(X_t\in E\mid X_0\in E)-\mu}{1-\mu}.
$$

During a short time $h$, exactly one ring occurs with probability $h+O(h^2)$ and two or more occur with probability $O(h^2)$. Given a single ring, its coordinate is uniform. Starting inside $E$, we exit precisely when that coordinate is forced **and** the new coin picks the other value. Thus

$$
\Pr(X_h\notin E\mid X_0\in E)=\frac{h}{2s}\sum_j F_j+O(h^2).
$$

Substitute and use the counting fact. The factor $1/2$ comes from redrawing. Always flipping at a ring would double the rate.

## Proof 2. Follow a Walsh character

Set $g=(f-\mu)/\sqrt{\mu(1-\mu)}$. Expand it in the orthonormal basis of parity functions on the fair cube,

$$
\chi_A(x)=(-1)^{\sum_{j\in A} x_j},\qquad
\widehat g(A)=\mathbb E[g(X_0)\chi_A(X_0)].
$$

For $\chi_A$ to retain its conditional mean given $X_0$, none of the clocks in $A$ may ring. Otherwise a fresh fair sign makes that mean zero. The no-ring probability is $e^{-t|A|/s}$. Orthogonality now gives the entire curve,

$$
C(t)=\sum_{A\ne\varnothing}\widehat g(A)^2 e^{-t|A|/s},
\qquad
-C'(0)=\frac1s\sum_{j=1}^s\sum_{A\ni j}\widehat g(A)^2.
$$

Averaging over bit $j$ kills exactly the terms containing it. By Parseval the inner sum is

$$
q_j=\mathbb E\!\left[\operatorname{Var}(g(X_0)\mid X_{0,-j})\right].
$$

Each pair of words differing only in bit $j$ contributes zero conditional variance unless exactly one is accepted. There are $|E|F_j$ such pairs among $2^{s-1}$ pairs. On each, $f$ has conditional variance $1/4$. Consequently

$$
q_j=\frac{2\mu F_j}{4\mu(1-\mu)}
=\frac{F_j}{2(1-\mu)}.
$$

Sum and apply the counting fact. Equivalently, $q_j$ is the expected square of the last martingale increment when we reveal bit $j$ last. The initial decay rate averages this quantity over choices of the last bit.

## Same slope, different curves

For a rule depending on a single bit, $C(t)=e^{-t/s}$. For parity of all bits, $C(t)=e^{-t}$. These are the extreme possible rates since the nonconstant Walsh weights sum to one and $1\le |A|\le s$.

Even at the same density and DTC, two rules can lose correlation differently. On three bits label words by their binary values and set $u=e^{-t/3}$. Both rows have $\mu=1/2$, DTC $=1/2$ bit and $-C'(0)=1/2$.

| Accepted words | $C(t)$ | $C(3\ln 2)$ |
|---|---|---|
| 0, 1, 2, 4 | $(3u+u^3)/4$ | $13/32$ |
| 0, 1, 2, 5 | $(u+u^2)/2$ | $3/8$ |

The slope fixes the mean Walsh degree divided by $s$. The full curve depends on its distribution.

## What Poisson and Berry–Esseen approximate

Let $K_t$ count the coordinates where $X_t$ differs from $X_0$. A bit is redrawn at least once with probability $\epsilon_t=1-e^{-t/s}$. After any positive number of redraws it differs from its original value with probability $1/2$. Independence across bits gives

$$
K_t\sim\operatorname{Bin}(s,p_t),\qquad p_t=\frac{1-e^{-t/s}}{2}.
$$

Thus $C(t)=C_s(\epsilon_t)$ in the [scalar noise calculation](https://github.com/rbajaj5/collatz-conditional-information/blob/3e839e3e5435898a1f585f49c2a18f327eefff8c/noise-threshold.md). The count tells us how many bits changed. Which bits changed can still matter to $f$.

### Few changes

Use total variation $d_{\mathrm{TV}}(P,Q)=\sup_B |P(B)-Q(B)|$. Two similar experiments give different finite bounds.

* **Run the clocks for time $t$.** Implement each redraw by toggling with probability $1/2$. The toggle counts $N_j$ are independent Poisson variables of mean $t/(2s)$. Their sum is Poisson with mean $t/2$, whereas $K_t$ counts how many $N_j$ are odd. These counts agree unless some coordinate toggled at least twice. The coupling gives

$$
d_{\mathrm{TV}}\big(\mathcal L(K_t),\operatorname{Pois}(t/2)\big)
\le \sum_j \mathbb E\binom{N_j}{2}
=\frac{t^2}{8s}.
$$

* **Redraw each bit independently with probability $\epsilon=c/s$**, $0\le c\le s$. The changed count $K$ is binomial with parameter $c/(2s)$. [Le Cam's inequality](https://msp.org/pjm/1960/10-4/pjm-v10-n4-p11-p.pdf) gives

$$
d_{\mathrm{TV}}\big(\mathcal L(K),\operatorname{Pois}(c/2)\big)
\le s\left(\frac{c}{2s}\right)^2=\frac{c^2}{4s}.
$$

For $c<s$, the exact clock time corresponding to this second experiment is $-s\ln(1-c/s)$. For fixed $t>0$ the atom $\Pr(K_t=0)$ tends to $e^{-t/2}$. Even after standardization, the Kolmogorov distance to any continuous distribution is at least half this jump in the CDF. A Gaussian approximation cannot become exact at fixed time.

### Many changes

Let $K\sim\operatorname{Bin}(s,p)$ with $0<p\le1/2$, and let $\Phi$ be the standard normal CDF. For one Bernoulli variable $B$, the third absolute centered moment is $p(1-p)(p^2+(1-p)^2)$. Apply [Berry–Esseen, Theorem 0.1 in Vershynin's *Two friendly proofs of the Berry–Esseen theorem* (v2)](https://arxiv.org/pdf/2602.06234#page=1) to the $s$ independent centered terms scaled by the standard deviation of their sum. For a universal constant $C_{\mathrm{BE}}$,

$$
\sup_x\left|\Pr\left(\frac{K-sp}{\sqrt{sp(1-p)}}\le x\right)-\Phi(x)\right|
\le C_{\mathrm{BE}}\frac{p^2+(1-p)^2}{\sqrt{sp(1-p)}}.
$$

This tends to zero when $sp\to\infty$. In particular, at $t=s\ln 2$ the clock gives $p=1/4$ and the factor multiplying $C_{\mathrm{BE}}$ is $5/(2\sqrt{3s})$. The theorem controls the **changed-bit count**. It gives no Gaussian limit for the binary acceptance decision or for the arithmetic sum of the changed switches.

## Arithmetic examples and reproduction

Take the acceptance rule $f=1_{\{\gcd(Z,T)=1\}}$ from [the two-tree model](ACCEPTANCE.md). For the critical family, the [single-switch sieve, §4](https://github.com/rbajaj5/collatz-conditional-information/blob/3e839e3e5435898a1f585f49c2a18f327eefff8c/PROOF.md#4-what-changes-at-single-switch-resolution) gives, uniformly in $j$,

$$
F_j=1-\kappa+o(1),\qquad
\kappa=\prod_{\ell\mid T,\ \ell\ \mathrm{prime}}\frac{\ell-2}{\ell-1}
\le \frac{\varphi(T)}T=\beta.
$$

Since $\mu=\beta+o(1)$ and $1-\beta\ge 1/17$ eventually, the identity gives $-C'(0)=(1-\kappa)/(2(1-\beta))+o(1)\ge 1/2-o(1)$. Only this asymptotic application uses the sieve. A slope bound alone does not establish the full noise threshold.

| Switches | Accepted | Exact initial decay rate | $C(1)$ |
|---|---:|---:|---:|
| 8 | 233/256 | $2880/5359$ | 0.596316359 |
| 15 | 22,431/32,768 | $690896896/1159346235$ | 0.555138390 |

Run from the repository root with Python 3.10 or later.

~~~sh
python poisson_dtc.py
~~~

[The verifier](poisson_dtc.py) compares conditional entropy counts, single-redraw exits and Walsh coefficients on all 270 nonconstant Boolean tables through three bits and on both [arithmetic examples](switch_cases.py). It checks $C(s\ln 2)$ independently by applying the transition matrix one coordinate at a time. These comparisons use exact fractions. The [recorded output](poisson-results.txt) also reports rounded entropy, $C(1)$, total variation and normal CDF calculations. The last column omits the universal Berry–Esseen constant.

This is an AI-assisted mathematical note for review. The finite identity concerns fair binary switches, with no global reciprocity or integer Collatz claim.
