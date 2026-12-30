# Which large partial quotients actually force a ray?

**I could not prove a return at unbounded depths for $\theta=\log_3 2$.** The exact test gives a fourth return through 19 at index **54,426,514**. The first $2^{26}$ convergents contain no return through 23.

There is a sharp obstruction to inferring more from large digits alone. Every rejected candidate with unit denominator and digit at least $M$ comes from one of **at most two intermediate fractions per step**. A single [different slope](ALMOST.md) sharing all $2^{26}$ digits attains the largest possible rejected digit $2M-2$ infinitely often in every row at every cutoff $n\ge23$. It never hits any of the four rays through 23.

This note gives two sufficient counting tests for the actual logarithm. They do not assume the [exact tail copies](LOG_RETURN.md).

## 1. Notation and finite result

Write $v_i=(\ell_i,m_i)$ for the convergent columns of $\theta$ from $v_0=(0,1)$. Let $Q$ be the product of odd primes through $n\ge5$ and $M=4Q$. We want $4\mid\ell_i+m_i$ and $Q\mid\det(v_i,w)$ for one common $w$. Use the four changes of coordinates from [ULTRAFILTER §3](ULTRAFILTER.md).

| $w$ | Image $(P,q)$ of $(\ell,m)$ | $y$ | $c$ |
|---|---|---|---|
| $(0,1)$ | $(\ell,m)$ | $\theta$ | $Q(3Q\bmod4)$ |
| $(3,1)$ | $(\ell,m)$ | $\theta$ | $3$ |
| $(5,3)$ | $(m,2m-\ell)$ | $1/(2-\theta)$ | $3$ |
| $(3,5)$ | $(\ell,2\ell-m)$ | $\theta/(2\theta-1)$ | $3$ |

A **candidate** is an ordinary convergent $r/q$ of $\xi=(c-y)/M$ with $q>1$, $\gcd(q,M)=1$ and next digit $a\ge M$. Write $s$ for its previous denominator and $h=[-s q^{-1}]_M$ in $0,\ldots,M-1$. The [exact criterion](ULTRAFILTER.md) says it passes precisely when

$$
a\ge M+h .
$$

Then $(cq-Mr)/q$ is an ordinary convergent of $y$ giving the specified return. Each row uses the denominator cutoff given by the image of $v_N$, where $N=67{,}108{,}864$.

| Prime cutoff | $(0,1)$ | $(3,1)$ | $(5,3)$ | $(3,5)$ | Returns |
|---|---:|---:|---:|---:|---:|
| 17 | 14 | 26 | 19 | 25 | 84 |
| 19 | 2 | 0 | 1 | 1 | 4 |
| 23 | 0 | 0 | 0 | 0 | 0 |

At cutoff 19 there are **seven** candidates. Here $M=19{,}399{,}380$. For a pass the index $i$ names $v_i$. For a rejection it names the left end of the step from $v_i$ to $v_{i+1}$, and the rejected intermediate column is $v_{i-1}+v_i$ in all three cases.

| $i$ | Row | Next digit $a$ | $M+h$ | $a-(M+h)$ |
|---:|---|---:|---:|---:|
| 8,468,215 | $(0,1)$ | 573,476,311 | 34,913,630 | +538,562,681 |
| 11,386,189 | $(3,5)$ | 216,066,752 | 25,890,622 | +190,176,130 |
| 20,961,731 | $(5,3)$ | 77,950,424 | 34,516,546 | +43,433,878 |
| 21,399,592 | $(3,1)$ | 26,356,693 | 35,875,776 | −9,519,083 |
| 54,426,514 | $(0,1)$ | 175,384,212 | 30,124,866 | +145,259,346 |
| 60,289,388 | $(5,3)$ | 19,793,979 | 29,537,777 | −9,743,798 |
| 64,946,532 | $(3,5)$ | 30,657,429 | 38,327,868 | −7,670,439 |

At cutoff 23 there is no candidate in this range. See the [complete endpoint scan](endpoint-64-results.txt), [exact digit witnesses](digit-64-results.txt), [original columns](rays-64-results.txt) and [independent fixed-slope scan](cusp-64-results.txt). The last scan uses the different, depth-independent slopes in [CUSPS](CUSPS.md), so its auxiliary digit sizes need not agree with the table.

## 2. Classifying every rejection

Let $U=(P_0,u),V=(P_1,d)$ be consecutive convergent columns of $y$, with next complete quotient $B=b+\beta$, $b\ge1$ integral and $0<\beta<1$. A strict intermediate column in this step is $U+tV$ with $1\le t<b$. Its denominator is $q=u+td$.

**Endpoint theorem.** Every rejected candidate pulls back to such a column with $t=1$ or $t=b-1$. Conversely, for a strict intermediate column $(P,q)$ with $q>1$ and $P\equiv cq\pmod M$ put

$$
h=\left\lfloor\frac{M}{t+u/d}\right\rfloor,\qquad
a=h+\left\lfloor\frac{M}{B-t}\right\rfloor.
$$

It supplies a rejected candidate exactly when $a\ge M$. The two endpoint choices coincide for $b=2$.

**Proof.** Let $D$ be the next complete quotient in $\xi$ for a rejected candidate. By the pullback in [ULTRAFILTER §3](ULTRAFILTER.md), writing $Z=(cq-Mr,q)$, there is a unimodular neighbor $V$ of smaller positive denominator $d=(s+hq)/M$ with

$$
y=\frac{Z_P C+V_P}{q C+d},\qquad C=(D-h)/M\in(0,1).
$$

Here subscripts $P$ denote numerator components. The inequality $C>0$ uses $D>M$ and $h<M$. Divide $q=td+u$ with $0\le u<d$, and set $U=Z-tV$. Now $y$ has columns $U,V$ and complete quotient $B=t+1/C>t+1$. The determinant and the positive smaller denominator certify the predecessor, as in [CUSPS §3](CUSPS.md). If $d=1$, then $u=0$ and $U$ has numerator $\pm1$. The plus sign uses $V$ as the integer part. For the minus sign expand $V_P-1/B=[V_P-1;1,B-1]$ and replace $U$ by $U+V$, $t$ by $t-1$, $B$ by $B-1$. This is still a strict intermediate since $q=t>1$. After this adjustment the formulas for $q$ and $B-t$ are unchanged.

Conversely start with an intermediate column $Z=U+tV=(P,q)$ satisfying the congruence. It is primitive, so $q$ is a unit modulo $M$. Set $r=(cq-P)/M$, $s=Md-hq$ and $r_0=cd-P_1-hr$. The stated floor gives $0<s<q$ since $\gcd(q,Md)=1$. Then $rs-qr_0=\pm1$ and substitution gives

$$
\xi=\frac{rD+r_0}{qD+s},\qquad D=h+\frac{M}{B-t}.
$$

If $a=\lfloor D\rfloor\ge M$, this is an ordinary convergent of $\xi$, and it fails because $B-t>1$. Conversely the earlier pullback forces these same parameters. When $2\le t\le b-2$, the first term in $D$ is at most $M/2$ and the second is strictly less than $M/2$. Hence only the two endpoints can qualify.

The first shared step of the rows is at original index 3. Earlier ordinary columns fail the test. The only earlier strict intermediate of denominator above one is $1/2$ for $1/(2-\theta)$, which fails modulo 4. At index 3 the fourth row has intermediate denominator one, and the other rows have determinants $3,-12,-16$ against the respective targets, none divisible by $Q$ for $n\ge5$.

## 3. A counting test using triples of digits

Fix $2\le J\le M/2$. Count the candidates in all rows with $a\ge 2M-J$, using the same original cutoff $N$ in each row. Let $H$ be the number of original positions $i$ with $4\le i<N$ where

$$
a_{i+1}=2,\qquad
\min(a_i,a_{i+2})\ge \left\lfloor\frac{M}{J-1}-1\right\rfloor .
$$

**If the candidate count exceeds $H$, some row passes.** In particular such an excess at unbounded depths would force one fixed ray by finite pigeonhole. This test does not evaluate the correction $h$.

Indeed a rejected digit at least $3M/2$ forces $t=b-t=1$, since either integer being at least 2 would make one summand at most $M/2$ and the other strictly less than $M$. For $b=2$ put $L=1/\beta=[a_{i+2};\ldots]$. The deficit is exactly

$$
2M-a=\left\lceil\frac{M}{1+d/u}\right\rceil+
       \left\lceil\frac{M}{1+L}\right\rceil .
$$

Both summands are positive. Each is at most $J-1$, proving the claimed flanking bounds by taking floors. The step $i=4$ gives original intermediate $(7,11)$, which fails modulo 4. For $i\ge5$ the reversed quotient $d/u$ has integer part $a_i$ in all four rows by the shared tail. At one position there is just one intermediate column, and it can meet at most one target since the four projective lines are distinct modulo 15.

**Finite example.** Take $J=1001$ at depth 19. The flanking bound is 19,398. In the sample the largest minimum of the two neighbors of a 2 is 16,411 at $i=33{,}212{,}421$, so $H=0$. Even at the final step, where the right neighbor is outside the sample, the left neighbor is just 80. Four candidates exceed $2M-J=38{,}797{,}759$. Thus the triple test alone certifies those four.

The two flanking requirements are genuine. In [ALMOST](ALMOST.md) both neighbors of a 2 can be made large enough to attain $2M-2$ in every row while avoiding actual returns through 23 forever.

## 4. A counting test without a coprimality filter

One can also change the scale and count **all** very large next digits. Choose an integer $H\ge1$, and put

$$
K=M\prod_{p\mid M}p^{\lfloor\log_p H\rfloor},\qquad \eta=(c-y)/K .
$$

For one row fix $X\ge2$. Let $A$ count convergents of $\eta$ of denominator $2\le N\le X$ with next digit at least $2K$. Let $B$ count convergents of $y$ with denominator at most $X/(H+1)$ and next digit at least $2(H+1)^2-1$.

**If $A>B$, this row returns through the original depth $n$.** The cutoff of the returned denominator of $y$ is at most $X$. Thus an excess at unbounded depths, even with changing rows, would again suffice.

For each fraction $R/N$ counted in $A$ put $g=\gcd(N,K)$. The pullback

$$
P=(cN-KR)/g,\qquad q=N/g
$$

is reduced, satisfies $P\equiv cq\pmod{K/g}$ and obeys

$$
q^2|y-P/q|=\frac{K}{g^2}N^2|\eta-R/N|<\frac1{2g^2}.
$$

Legendre's theorem makes it a convergent. If $q=1$, then $g=N\ge2$ and $y$ is within $1/8$ of an integer, impossible for the four slopes by $5/8<\theta<7/11$. If $g\le H$, then $g\mid K/M$ by construction and this is a return. Otherwise $q\le X/(H+1)$. The reciprocal normalized error is the next complete quotient plus the previous denominator ratio, hence strictly less than the next digit plus 2. The digit is therefore at least $2g^2-1$, so the fraction is counted in $B$. Distinct fractions have distinct pullbacks, giving the test by injection.

The two excesses in §§3–4 are sufficient conditions. Neither has been proved at unbounded depths for this logarithm. The [sharp counterexample](ALMOST.md) explains the risk of dropping the denominator condition at the original scale.

## 5. Reproduction

Generate the $2^{26}$ digits and check their digest using [LOG_RETURN §5](LOG_RETURN.md). Run with assertions enabled.

~~~sh
set -e
python -m unittest -v
python ultrafilter_check.py digits.txt > columns.txt
diff -u rays-64-results.txt columns.txt
python digit_witness.py digits.txt > witnesses.txt
diff -u digit-64-results.txt witnesses.txt
python endpoint_scan.py digits.txt > candidates.txt
diff -u endpoint-64-results.txt candidates.txt
for q in 255255 4849845 111546435
do
    cc -O3 -std=c17 -DODD_PRODUCT=$q cusp_scan.c -o cusp_scan
    ./cusp_scan < digits.txt
done > fixed.txt
diff -u cusp-64-results.txt fixed.txt
~~~

To reproduce the flanking maximum, run

~~~sh
python - <<'PY'
from ultrafilter_check import read_digits
a = read_digits('digits.txt')
print(max((min(a[i-1], a[i+1]), i) for i in range(4, len(a)-1) if a[i] == 2))
print(list(a[-2:]))
PY
~~~

The [endpoint verifier](endpoint_scan.py) scans original convergents and both possible intermediate columns per step. It encloses the needed floors using the certified forward and reversed digits. An unresolved floor at the cutoff causes failure. A [separate test](test_endpoint_scan.py) expands the four $\xi$ directly from rational enclosures at smaller depths. The [fixed-slope verifier](cusp_scan.c) uses separate continued fractions and checks the large intermediate matrix entry at digit 47,089,149 under the bounds tested in [test_cusps.py](test_cusps.py).
