# Ultrafilters and the actual convergents of log₃ 2

**New scan.** [Which large partial quotients actually force a ray?](THRESHOLD.md) classifies the rejections, gives two counting tests and finds four returns through 19 in $2^{26}$ convergents. [A sharp obstruction](ALMOST.md) shows why missing by one at every depth cannot suffice.

**The prescribed finite-intersection property is still open here.** There are two different assertions about the actual convergents. We prove that some compatible local directions recur together, even for adjacent pairs and prime powers. To use [RAYS.md](RAYS.md) we need one of four specified directions. We reduce that question exactly to a partial quotient inequality and exhibit a continued fraction for which every test at a single odd prime power recurs but the joint test fails.

For $\log_3 2$, exactly two of the first $2^{24}$ columns pass the original test through 19. See [the integer output](ultrafilter-results.txt) and §5. The [relaxed test](OMISSIONS.md) permits some missing primes. A [separate theorem](BOX.md) proves prescribed returns for a wider class of approximations.

**Follow-up.** The [two-denominator criterion](MEDIANT.md) removes the next-digit requirement by changing the auxiliary slopes. The [expanded search](FORCING.md) certifies 33,554,432 convergents and gives an exact forcing length through prime 17. Section 5 below retains the original, shorter run for reproducibility.

## 1. Which finite intersections suffice?

Write $\theta=\ln 2/\ln 3=[0;a_1,a_2,\ldots]$. Use $v_{-1}=(1,0)$, $v_0=(0,1)$ and $v_i=v_{i-2}+a_i v_{i-1}=(\ell_i,m_i)$. All sets of indices below use $i\ge1$. Put

$$
\mathcal R=\{(0,1),(3,1),(5,3),(3,5)\},\qquad Q_n=\prod_{3\le p\le n}p
$$

with $p$ prime. Write $[x,y]=\det(x,y)$, and define

$$
A=\{i:4\mid\ell_i+m_i\},\quad B_{p,w}=\{i:p\mid [v_i,w]\},\quad
E_n(w)=A\cap\bigcap_{3\le p\le n}B_{p,w},\quad E_n=\bigcup_{w\in\mathcal R}E_n(w).
$$

One direction must work at all the odd primes in a given intersection. The test $B_{p,w}$ says exactly that the localization of $\mathbb Z^2/(\mathbb Z v_i+\mathbb Z w)$ at $p$ is nonzero. Its reduction modulo $p$ is nonzero exactly when the two columns lose rank, and [Nakayama's lemma](https://stacks.math.columbia.edu/tag/00DV) applies to this finitely generated module. This identifies the test at a given index.

**Proposition.** For this $\theta$ the following are equivalent.

1. Every $E_n$ is nonempty, even if only one witness is requested at each depth.
2. For a single $w\in\mathcal R$, the family consisting of $A$ and all $B_{p,w}$ has the finite-intersection property, meaning every finite subfamily has nonempty intersection.
3. For a single $w$, every $E_n(w)$ is infinite.
4. Some free ultrafilter on the positive indices contains $A$ and every $B_{p,w}$ for a single $w$.
5. The closure of the actual projective columns in $\mathbb P^1(\mathbb Z/4)\times\prod_{p\ {\rm odd}}\mathbb P^1(\mathbb F_p)$ contains a point with direction $(1,3)$ modulo 4 and direction $w$ at every odd prime for some $w\in\mathcal R$.

**Proof.** In (1) a fixed direction works at unbounded depths by finite pigeonhole. The sets for that direction decrease, which gives (2). For (2) to imply (3) the key point is that $[v_i,w]\ne0$ for every eligible index and target. The fractions are positive and at most one, excluding three targets. The remaining target $3/5$ is reduced and the denominators start $1,2,3,8$ at indices 1 through 4, then increase. They skip 5. Thus every fixed index fails at some odd prime and every finite list of indices is excluded at some common depth. If a nonempty $E_n(w)$ were finite, a deeper one would be empty.

Consequently one may adjoin **all cofinite sets** to the family in (3) and retain finite intersection. Extend the resulting filter to an ultrafilter by the [ultrafilter lemma](https://www.math.columbia.edu/~martinez/Notes/hindmantheorem.pdf). It is free. Closure under finite intersections gives (4) ⇒ (1). Finally, primitivity implies that the mod-4 sum test picks out exactly the projective class of $(1,3)$. Basic neighborhoods specify finitely many coordinates, giving (2) ⇔ (5). ∎

This also explains what remains to prove. Extending a filter already requires its finite intersections to be nonempty. Choosing an ultrafilter separately at each prime cannot supply a common index.

## 2. A simultaneous recurrence theorem with unspecified targets

For the **actual sequence**, there exist two systems of local directions, transverse at every prime, for which every finite set of requirements on two adjacent columns holds infinitely often. This works even with all prime powers. The following quantitative proof holds for any irrational slope.

Take a free ultrafilter $\mathcal V$ on prefix lengths and let

$$
\mu(H)=\lim_{N\to\mathcal V}\frac{|H\cap\{1,\ldots,N\}|}{N}.
$$

The limit exists by compactness of $[0,1]$. This finitely additive probability vanishes on finite sets. At each index consider the ordered pair of projective directions of $(v_i,v_{i+1})$. Its determinant is a unit at every prime.

Partition first modulo 4, then successively by odd primes. There are 6 choices for the first line modulo 4 and 4 transverse choices for the second. Over $\mathbb F_p$ there are $p+1$ choices followed by $p$ different choices. At each step keep a child cell of greatest $\mu$ inside the previous cell. The resulting nested cells through depth $n$ have

$$
\mu(C_n)\ge\frac{1}{24\prod_{3\le p\le n}p(p+1)}.
$$

Indeed a finite partition cannot have all its pieces below the mean. Each cell therefore has positive upper asymptotic density. To specify all prime powers instead, interleave lifts from $p^e$ to $p^{e+1}$ after the first condition at $p$. Each line has $p$ lifts by normalizing one unit coordinate. This costs at most a further factor $p^2$ per lift of the pair. Every finite stage still has positive mass. As in §1, there is a single free ultrafilter on indices containing all these cells.

This produces compatible directions chosen from the orbit. The choice of a largest cell gives no lower bound on the mass of a prescribed cell, even the first one modulo 4.

## 3. An exact digit test for the four prescribed directions

Here is a way to attack (1) without searching for a recurring word in the continued fraction of $\theta$. Fix $n$, put $M=4Q_n$ and use the row corresponding to $w$. In the first row $c$ is the unique representative in $[1,M]$ with $c\equiv0\bmod Q_n$ and $c\equiv3\bmod4$.

| $w$ | Transformed column $(P,q)$ | Slope $y$ | $c$ |
|---|---|---|---|
| $(0,1)$ | $(\ell,m)$ | $\theta$ | CRT as above |
| $(3,1)$ | $(\ell,m)$ | $\theta$ | $3$ |
| $(5,3)$ | $(m,2m-\ell)$ | $1/(2-\theta)$ | $3$ |
| $(3,5)$ | $(\ell,2\ell-m)$ | $\theta/(2\theta-1)$ | $3$ |

Set $\xi=(c-y)/M\in(0,1)$. Consider an ordinary convergent $r/q$ of $\xi$ with $q>1$ and $\gcd(q,M)=1$. Write $r_0/s$ for its predecessor, $a$ for the **next** digit and $h$ for the unique integer with

$$
0\le h<M,\qquad s+hq\equiv0\pmod M .
$$

**Digit criterion.** The indices in $E_n(w)$ correspond exactly to these convergents of $\xi$ satisfying

$$
\boxed{a\ge M+h},\qquad P=cq-Mr .
$$

Thus a next digit at least $2M-1$ suffices with the denominator conditions, and a digit at least $M$ is necessary. The irrational $\xi$ varies with the depth. A large digit somewhere in the original expansion of $\theta$ alone does not establish the criterion.

**Proof of the change of variables.** In each row the congruences are exactly $P\equiv cq\bmod M$. For the last two rows $P-3q$ is $3\ell-5m$ or $3m-5\ell$, respectively, and is a unit multiple of $\ell+m$ modulo 4. These transformations are unimodular. To check the indexing directly, $2^8>3^5$ and $2^{11}<3^7$ give $5/8<\theta<7/11$. Put $t=(2\theta-1)/(2-3\theta)\in(2,3)$. With $t$ a complete quotient the three expansions are

$$
\theta=[0;1,1,1,t],\quad
1/(2-\theta)=[0;1,2,1,t],\quad
\theta/(2\theta-1)=[2;t].
$$

The third row maps column $i$ to column $i$ for $i\ge1$. The fourth maps column $i$ to column $i-3$ for $i\ge3$. This follows by substituting the displayed fractions or matching the initial frames and common tail. The original sums at $i=1,2,3$ are $2,3,5$. No denominator-one convergent of any $y$ has numerator $3\bmod4$. Hence restricting to $q>1$ loses no return.

**Proof of the threshold.** A returning $P/q$ of $y$ gives $\gcd(q,M)=1$ by primitivity and $r=(cq-P)/M$ coprime to $q$. Then

$$
|\xi-r/q|=\frac{|y-P/q|}{M}<\frac{1}{Mq^2}<\frac{1}{2q^2},
$$

so $r/q$ is a convergent by [Legendre's theorem](https://webspace.science.uu.nl/~beuke106/getaltheorie/getalscript.pdf#page=88).

Starting now from either such $r/q$ or any candidate on the $\xi$ side, write $D=[a;\ldots]$ for the next complete quotient. Set

$$
u=(s+hq)/M,\qquad P_0=cu-r_0-hr,\qquad B=(D-h)/M .
$$

Then $0<u<q$, $Pu-qP_0=qr_0-rs=\pm1$ and direct substitution gives

$$
y=\frac{PB+P_0}{qB+u},\qquad qB+u=\frac{qD+s}{M}>0 .
$$

For a reduced rational $P/q$ with $q>1$, its two finite regular continued fractions give the two possible predecessor columns with denominator strictly between 0 and $q$, one per determinant sign. Indeed splitting the last digit $d\ge2$ into $d-1,1$ reverses the sign, and $Pu\equiv\pm1\bmod q$ fixes $u$ for each sign. The side of $P/q$ on which $y$ lies fixes the sign since $qB+u>0$. Thus if $P/q$ is a convergent its actual predecessor must be $(P_0,u)$, forcing $B>1$. Conversely if $B>1$ append that complete quotient to the expansion with predecessor $(P_0,u)$. This makes $P/q$ a convergent of $y$. Since $D$ is irrational, $B>1$ is exactly $a\ge M+h$. ∎

The restriction $q>1$ matters. For $(3,5)$, $0<\xi<1/M$ gives a spurious candidate $0/1$ if one uses $s=h=0$. The image $3/1$ is not a convergent of $[2;t]$.

## 4. Why even infinite single-prime recurrence cannot finish the proof

**Counterexample.** After any finite continued-fraction prefix there is an irrational extension on which every projective direction modulo each odd prime power occurs infinitely often together with $A$, yet $E_5$ is finite. Here $Q_5=15$. This extension is a different slope.

Write $x,y$ for the current adjacent columns. Appending two positive digits $a,b$ replaces them by $x'=x+ay$, $y'=y+bx'$. First arrange $y'$ on the line $(1,3)$ modulo 4. Choose $a$ so that $[x',(1,3)]$ is odd, then solve the linear congruence for $b$ modulo 4. The new first column has odd sum. From now on take both digits divisible by 4, so only the second column in each pair passes $A$.

List every primitive direction $t$ modulo each odd prime power $q^e$ infinitely often. At that step require the new second column to have direction $t$ there, and direction $(1,1)$ modulo $r$, where $r=3$ if $q\ne3$ and $r=5$ otherwise. For each target $z$ modulo its modulus $d$, avoid $[x+ay,z]=0$ modulo the underlying prime. At most one residue of $a$ is forbidden there by unimodularity. Having chosen $a$, take

$$
b\equiv -[y,z]\,[x+ay,z]^{-1}\pmod d .
$$

Both choices can be made by the Chinese remainder theorem including the condition modulo 4, using positive representatives. A primitive column with zero determinant against a primitive target modulo a prime power is a unit multiple of it, by normalizing a unit coordinate. But $[(1,1),w]$ takes the values $1,-2,-2,2$ on the four rays. None vanishes modulo $r$. Every new pair therefore fails the joint test. ∎

The same construction works for any fixed number $k$ of odd primes tested jointly. Reserve $k+1$ odd primes and use one outside each requested tuple as the obstruction. In contrast, [RAYS §6](RAYS.md) gives an extension of the same prefix with all required intersections.

## 5. Exact finite evidence and reproduction

The first $16{,}777{,}216$ actual convergents give the following counts, with each index counted once in the union.

| Last prime | $Q_n$ | $(0,1)$ | $(3,1)$ | $(5,3)$ | $(3,5)$ | Union |
|---|---:|---:|---:|---:|---:|---:|
| 11 | 1,155 | 1193 | 1202 | 1248 | 1181 | 4824 |
| 13 | 15,015 | 98 | 92 | 88 | 82 | 360 |
| 17 | 255,255 | 3 | 7 | 6 | 8 | 24 |
| 19 | 4,849,845 | 1 | 0 | 0 | 1 | 2 |
| 23 | 111,546,435 | 0 | 0 | 0 | 0 | 0 |

At depth 19 the two witnesses, reduced modulo $4Q_{19}=19{,}399{,}380$, are

| Index | Column | Direction |
|---:|---|---|
| 8,468,215 | $(14549535,12556589)$ | $(0,1)$ |
| 11,386,189 | $(11248329,18747215)$ | $(3,5)$ |

Among the first 65,536 indices, the 10,976 columns meeting the sum test collectively visit all $p+1$ directions at every individual odd prime through 23. There is no simultaneous return through 17 in that shorter prefix. The two larger witnesses certify all prescribed intersections through 19 for their respective rays. They give no bound on the outstanding prime tails at those indices.

Run with Python 3.10+, assertions enabled, a C17 compiler and GMP. The [integer interval proof](DIGITS.md) certifies the full digit sequence before output. The final denominator has 28,723,214 bits.

~~~sh
python -m unittest -v test_ultrafilter
cc -O3 -std=c17 certified_cf.c -lgmp -o certified_cf
./certified_cf 16777216 > digits.txt
python ultrafilter_check.py digits.txt | diff -u ultrafilter-results.txt -
sha256sum digits.txt
~~~

Expected SHA-256 of the space-separated digits with final newline

~~~text
8dc8b0f3d7e413a9bb47a223cb3d1d726277450a16d2d056c988d17f8126bf9c
~~~

The [tests](test_ultrafilter.py) compare the digit criterion against both the original congruences and the transformed columns using rational endpoints enclosing $\theta$. They also exercise the counterexample through cubes of primes up to 17. The [scan](ultrafilter_check.py) propagates columns modulo a common multiple of all test moduli. It omits $v_0$.

**Audit question.** Can one force the next-digit inequality in §3 for at least one row at unbounded depths for this particular logarithm? A proof would supply (1). The step from that recurrence to a separated totient limsup also uses the prime-tail input specified in [RAYS §4](RAYS.md).
