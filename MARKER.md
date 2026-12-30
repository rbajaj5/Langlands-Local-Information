# One digit can change the answer even when every modular test passes

This addresses a possible route to [the exact-copy question](LOG_RETURN.md). For an irrational slope $[0;a_1,a_2,\ldots]$ starting with $1,1,1,2$, call the desired property **R**. For every $L\ge1$ the string $a_5,\ldots,a_{4+L}$ must occur later immediately after a 1.

## 1. The two slopes

**Theorem.** Fix **any** finite initial word $W=(a_1,\ldots,a_N)$ of $\log_3 2$, $N\ge5$. There are pairs of transcendental slopes agreeing with $W$ that differ in just one partial quotient, at position $N+1$, by exactly one. The following statements hold for both slopes.

* Every prefix of the original digit sequence occurs infinitely often.
* For every $m\ge2$ and every $L$, copies of $a_5,\ldots,a_{4+L}$ **modulo $m$** occur infinitely often immediately after an **actual 1**.
* Each of the four prescribed rays is hit infinitely often at every depth.
* Both slopes have irrationality exponent 2.

One member satisfies R. The other has **no** such exact copy of length $N-3$. In either role the set of possible slopes has Hausdorff dimension one in the cylinder of $W$. The two sequences even have identical digit tails from $N+2$ onward. This is a statement about alternative extensions of $W$. It does not decide R for the logarithm.

## 2. Construction

Fix an integer $S>\max(10,1+\max W)$. Use single-digit blocks for all positive integers except $S,S+1$, together with one special block

$$
B=(S+1),W,S .
$$

The first digit identifies the type of block. Take an infinite concatenation $D$ in which every finite sequence of allowed blocks occurs infinitely often. For instance one can list, at stage $j$, all sequences of at most $j$ blocks with singleton values at most $j$. Form the two sequences

$$
W,(S-1),D \qquad\text{and}\qquad W,S,D .
$$

The first initial segment $W,(S-1)$ consists of permitted singletons. The other initial segment $W,S$ is a suffix of $B$. Any prefix extends up to a block boundary, so every prefix of either sequence occurs again arbitrarily far out. This reasoning also works for the first sequence with the four starting digits changed to a single 1. Thus the first slope satisfies R.

In the second sequence **every** occurrence of $S$ is immediately preceded by $W$. A copy of $a_5,\ldots,a_N,S$ would therefore be preceded by $a_4=2$, excluding R. Yet any finite word modulo $m$ can be realized by singletons, using larger representatives to avoid the two excluded values. A prescribed 1 can be kept unchanged. This proves the modular claim, including simultaneous tests at finitely many moduli by using their lcm.

Both sequences contain every binary word on 1 and 2 infinitely often. The [finite steering argument](BINARY.md) therefore supplies every ray, even from an unknown starting frame. Alternatively apply [PREFIX §3](PREFIX.md) separately to each of its four contexts, using the modular universality just proved.

The next section makes the size and Diophantine assertions precise. The particular listing example above is only needed for the combinatorial conclusions.

## 3. Full dimension despite the difference of one

For a continued-fraction cylinder $I$ put $s=q_{\rm prev}/q_{\rm cur}\in[0,1]$. Its relative length after appending a digit $d$ is

$$
r_d(s)=\frac{1+s}{(d+s)(d+1+s)}.
$$

This follows from the endpoint difference $1/(q_{\rm cur}(q_{\rm cur}+q_{\rm prev}))$. At step $i\ge1$ of $D$, allow the special block and all permitted singletons up to $S+i$. Assign probabilities proportional to the resulting cylinder lengths. These cylinders have disjoint interiors. Their relative lengths sum to at least

$$
z=1-4/S>0,
$$

since the deleted tail beyond $S+i$ costs at most $2/(S+i+1)$ by telescoping, and the two excluded singletons cost at most $4/S^2$ together. The special block only increases the sum.

Every fixed finite block list is eventually allowed and then has conditional probability bounded below by a positive constant depending only on that list. Indeed the digit ratios are at least $1/((d+1)(d+2))$ and the normalizations are at most one. Iterating the avoidance bound on disjoint groups of steps gives infinitely many occurrences almost surely. Taking a countable intersection gives the required $D$.

For a cylinder $I$ ending at a block boundary after $i$ steps, the resulting probability measure satisfies

$$
\mu(I)\le C_{W,S}|I|z^{-i}\le C'_{W,S}|I|^{1-\log_2(1/z)}.
$$

For the second inequality use $|I|\le 2^{1-i}$ from denominator growth. To pass to an arbitrary interval of length $h$, stop each branch at the first block boundary with cylinder length at most $h$. The parent has length greater than $h$, so its block count is $O(1+\log(1/h))$. The last relative length is at least $c_{W,S}(1+\log(1/h))^{-2}$ by the singleton cap or the fixed length and digits of $B$. Thus at most $O_{W,S}((1+\log(1/h))^2)$ disjoint stopped cylinders meet the interval. For every $s_0<1-\log_2(1/z)$ we obtain $\mu(J)\le C_{s_0,W,S}|J|^{s_0}$ for intervals $J$. Any cover of a set of full measure therefore has total $s_0$-cost bounded below. Letting $S$ grow gives dimension one.

The other sequence is obtained by changing the finite prefix, a bi-Lipschitz map on the closed cylinder since both prefix maps have derivative bounded above and away from zero. Thus both sets have the same dimension. Each slope has $a_n=O_{W,S}(n)$ and exponentially growing denominators. The error bounds for convergents and Legendre's criterion give irrationality exponent 2. Removing the countably many algebraic numbers from either side has no effect on the dimension.

## 4. Even strong separation from algebraic numbers is compatible

For any fixed $\varepsilon>0$ one may additionally impose the following inequalities on both slopes $z$ and on their changed-prefix transforms $x$ from [LOG_RETURN](LOG_RETURN.md). For each degree $d\ge1$ and all sufficiently large heights $H(\gamma)$ of real degree-$d$ algebraic numbers,

$$
|z-\gamma|\ge H(\gamma)^{-(1+\varepsilon)(d+1)} ,
$$

and likewise for $x$. Height means the largest absolute coefficient of the primitive minimal polynomial.

Indeed at dyadic height $H\le H(\gamma)<2H$ there are $O_d(H^{d+1})$ candidates by counting polynomials and their roots. Covering the violating intervals and summing over dyadic heights shows that infinitely many violations have Hausdorff dimension at most $1/(1+\varepsilon)$. A countable union over $d$ has the same upper bound. Both changes of prefix and their inverses preserve this bound, on each fixed cylinder. Removing all these exceptions still leaves dimension one.

In particular one can require much stronger eventual separation from quadratics than the explicit estimate in [LOG_RETURN §3](LOG_RETURN.md). The size of that lower bound alone cannot force R. The obstruction concerns **exact** copies. The modular copies are already sufficient for the original ray application.
