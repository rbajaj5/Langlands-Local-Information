# A sharp digit bound can be missed by one in every row

Here is a single **different slope**, agreeing with $\log_3 2$ for the first $2^{26}$ positive digits, that defeats two possible weakenings of the [exact digit test](ULTRAFILTER.md). A largest possible near miss occurs infinitely often in every row. Arbitrarily large digits occur in every compatible nonunit denominator class. No prescribed return through 23 ever occurs.

## 1. Statement

Keep the four rows $w$, the transformed slopes $y$, the integer $c$ and $\xi=(c-y)/M$ from [ULTRAFILTER §3](ULTRAFILTER.md), now formed using the new slope. Put $M_*=4Q_{23}=446185740$. For **every** fixed $n\ge23$, $M=4Q_n$, and every row, the construction has both properties below.

* Infinitely many ordinary convergents $R/N$ of $\xi$ with $N>1$ and $\gcd(N,M)=1$ have $h=M-1$ and next digit $2M-2$. They miss the threshold $M+h$ by exactly one. No unit candidate passes.
* For every $d\mid M$, next digits at $\gcd(N,M)=d$ are unbounded **if and only if** $M_*\nmid M/d$. At depth 23 this includes every $d>1$, even a single prime. Each row also has infinitely many original transformed convergents $P/q$ with $\gcd(cq-P,M)=M/d$ in these cases.

There are uncountably many such extensions, all of irrationality exponent 2, hence also transcendental examples. These assertions concern what finite data and near misses can imply. They do not determine the tail of the logarithm.

**Why the restriction on $d$ is necessary.** Pull back a reduced fraction $R/N$ using $P=(cN-MR)/d$, $q=N/d$. This is reduced since $\gcd(cN-MR,N)=d$. We have

$$
P\equiv cq\pmod{M/d},\qquad
q^2|y-P/q|=\frac{M}{d^2}N^2|\xi-R/N|.
$$

For fixed $M,d$, unbounded next digits would give arbitrarily late ordinary convergents of $y$ by Legendre's theorem. If $M_*\mid M/d$, these are returns through 23, since $c$ reduces to the corresponding value there. This contradicts avoidance. The same avoidance excludes all successful unit candidates by the exact criterion.

## 2. Two ways to append digits

Start with the [certified prefix](THRESHOLD.md) missing every target through 23. Write $X,Y$ for the current adjacent original columns. They have determinant $\pm1$. Each stage has one chosen modulus $M$, row $w$ and either a unit near miss or a permitted $d$ as its goal.

For either choice first specify a primitive projective direction $z$ modulo $M$. The genuine direction has component $(1,3)$ modulo 4 and $w$ at every odd prime. For a unit near miss use this genuine direction. For a permitted $d$ modify it as follows.

* At each odd prime dividing $d$ use $(1,1)$.
* Modulo 4 use $(1,1)$ if $2\parallel d$, or $(1,0)$ if $4\mid d$.

For the modified direction, $M_*\nmid M/d$ ensures that at least one modification is at a prime through 23. Each such modification excludes all four rays at that prime. Indeed the determinants of $(1,1)$ against the four rays are $1,-2,-2,2$ and the two altered mod-4 directions fail the sum test. Moreover any column on this modified line has $\gcd(cq-P,M)=M/d$ in its chosen transformed row. This follows from the same determinants, and from $cq-P\equiv\pm(\ell+m)\pmod4$.

Choose a large digit $a$ so that $U=X+aY$ is transverse to $z$ at every prime of $M$ and avoids all four targets modulo 23. As $a$ ranges over a prime field these columns give distinct projective points by unimodularity. At most one residue is forbidden at each prime other than 23 and at most five there. Choose residues and apply the Chinese remainder theorem. Thus $U$ is safe, and the determinant $[U,z]$ is a unit modulo $M$. We can put $Y+tU$ on the desired line by choosing

$$
t\equiv-[Y,z][U,z]^{-1}\pmod M .
$$

**Nonunit case.** Append a large digit $b\equiv t\pmod M$, making $V=Y+bU$ a safe column on the modified line. Its transformed image $P/q$ is an ordinary convergent of $y$ by the shared tail in ULTRAFILTER. The next stage starts with a digit tending to infinity. Along repeated uses of this goal, $q^2|y-P/q|\to0$. In lowest terms

$$
\frac{R}{N}=\frac{cq-P}{Mq},\qquad
R=\frac{cq-P}{M/d},\qquad N=dq,\qquad \gcd(N,M)=d .
$$

Indeed $\gcd(cq-P,q)=1$ and $\gcd(cq-P,M)=M/d$. The displayed error identity in §1 implies $N^2|\xi-R/N|\to0$, so eventually these fractions are convergents with next digits tending to infinity. This last implication follows from Legendre's theorem and the convergent error formula.

**Unit near miss.** Append $b>M$ with $b+1\equiv t\pmod M$, then append the digit 2. The new columns $V=Y+bU$ and $U+2V$ are both safe. Indeed $U+V$ is on the genuine line, so its sum is even. Transversality at 2 forces the sum of $U$ to be odd, making the other two sums odd as well. The column $U+V$ itself is skipped.

Write $U'=(P_0,u)$, $V'=(P_1,v)$ for the transformed images and $(P,q)=U'+V'$. Then $v>Mu$, $q=u+v$ and $P\equiv cq\pmod M$. If $L>M$ is the complete quotient starting with the next stage's first digit, then the complete quotient after $V'$ is $2+1/L$. Hence

$$
y=\frac{P B+P_1}{q B+v},\qquad B=\frac{L}{L+1}<1 .
$$

Set $h=\lfloor Mv/q\rfloor=M-1$, $s=Mv-hq$, $R=(cq-P)/M$ and $R_0=cv-P_1-hR$. We have $0<s<q$, $Rs-qR_0=\pm1$ and

$$
\xi=\frac{R D+R_0}{q D+s},\qquad D=MB+h\in(2M-2,2M-1).
$$

Thus $R/q$ is an ordinary convergent of $\xi$ by the unimodular predecessor test. The denominator $q$ is a unit modulo $M$ by primitivity of $U'+V'$, and $s+hq=Mv$ gives exactly the required $h$. Only the intermediate column of $y$ produced this candidate.

## 3. One infinite extension

List all the countably many goals. At stage $j\ge1$ take goal $1+v_2(j)$ in this list, replacing it temporarily by a fixed unit goal through 23 if its modulus exceeds $jM_*$. Each fixed goal still occurs infinitely often. Take each freely chosen digit $a,b$ from $(jM_*,jM_*+2M]$ in the required residue class modulo $M$. This ensures both the strict inequalities and at least two choices at each stage. All later digits are $O(i)$ in their digit index $i$, so exponential denominator growth and the convergent error formula give irrationality exponent 2. Distinct choices yield distinct infinite expansions.

The [tests](test_almost.py) check all classes at depth 23, the restrictions at depth 29, and both types of candidate against rational enclosures of the transformed fractions. Run with Python 3.10 or later.

~~~sh
python -m unittest -v test_almost
~~~
