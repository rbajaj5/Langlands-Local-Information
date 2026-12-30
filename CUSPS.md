# Four fixed continued fractions for every depth

The four [prescribed returns](ULTRAFILTER.md) admit a test on **four numbers independent of the depth**. Three need just one denominator. The other needs two consecutive denominators with a ratio threshold between 4 and 7. In particular a growing next digit in a changing continued fraction is avoidable. Whether any of these tests succeeds at arbitrarily large depths for the given logarithm remains open.

## 1. Exact test

Let $\theta=\log_3 2=[0;1,1,1,2,a_5,\ldots]$, with convergents $\ell_i/m_i$ starting at $i=0$. For $n\ge3$ let $Q$ be the product of the odd primes through $n$, and $M=4Q$. A return to $w$ at $i\ge1$ means

$$
4\mid\ell_i+m_i,\qquad Q\mid\det((\ell_i,m_i),w).
$$

For each row use ordinary continued fractions with index zero for the integer part. Write $q$ for a convergent denominator at index $j$, $q_+$ for the next denominator. Brackets $[x]_4$ mean the residue in $\{0,1,2,3\}$.

| Target | Fixed slope | Exact denominator test |
|---|---|---|
| $(0,1)$ | $\xi=(3-1/\theta)/4$ | $Q\mid q$, $q$ odd, $q_+>(4+[q q_+]_4)q$ |
| $(3,1)$ | $1/(3-\theta)$ | $M\mid q$ |
| $(5,3)$ | $(2-\theta)/(5-3\theta)$ | $M\mid q$ |
| $(3,5)$ | $(2\theta-1)/(5\theta-3)$ | $M\mid q$ |

**Theorem.** In each row the successful denominators correspond bijectively to the returns. In the last three rows $j=i,i,i-3$, respectively. In the first row $q=\ell_i$, and if $r/q$ is the corresponding convergent then $m_i=3q-4r$.

The different treatment of the first row has a simple reason. For the last three targets the determinant is already a unit multiple of $\ell_i+m_i$ modulo 4. For $(0,1)$ the determinant is $\ell_i$, which must be odd at a return. Asking $4Q\mid\ell_i$ would lose all of them.

## 2. Three denominator sequences

Put $t=[2;a_5,a_6,\ldots]$. The three expansions, in row order after the first, are

$$
[0;2,2,1,t],\qquad [0;2,3,1,t],\qquad [1;1,a_5,a_6,\ldots].
$$

Indeed $1/(2-\theta)=[0;1,2,1,t]$ and $\theta/(2\theta-1)=[2;t]$ by substitution. Apply $y\mapsto1/(3-y)$ to $\theta$ and these two numbers. For $y=[0;1,u]$ the result is $[0;2,u+1]$, and for $y=[2;t]$ it is $1+1/(t-1)$.

Writing $(\ell,m)=(\ell_i,m_i)$, the resulting convergent columns are

$$
(m,3m-\ell),\quad (2m-\ell,5m-3\ell),\quad (2\ell-m,5\ell-3m).
$$

The first two identities start at $i=1$ and the third at $i=3$. They follow by checking the initial columns through $i=4$ and applying the shared recurrence thereafter. Each change has determinant $\pm1$, so no cancellation occurs. The three denominators are signed target determinants, each congruent to $\pm(\ell+m)$ modulo 4. This proves their tests. Extra initial denominators equal one, and at $i=1,2,3,4$ the original sums are $2,3,5,13$.

## 3. The first row only needs a fixed factor of four

Take $y=1/\theta=[1;1,1,2,a_5,\ldots]$. Its convergent $P/q=m_i/\ell_i$ occurs at index $i-1$. The odd-prime condition is already $Q\mid q$. At a hit primitivity forces $q$ odd, and the remaining condition is $P\equiv3q\pmod4$.

We use a basic continued-fraction fact. Given a column $(p,q)$ with $q>1$ and a proposed predecessor $(p_0,s)$ with $0<s<q$ and $ps-qp_0=\pm1$, the pair occurs in one of the two finite expansions of $p/q$. Splitting the last digit $d\ge2$ into $d-1,1$ reverses the sign. For each sign $ps\equiv\pm1\pmod q$ determines the predecessor uniquely. Appending any irrational complete quotient greater than one therefore gives an expansion with this pair.

**Forward.** Let $P_0/u$ precede $P/q$ in $y$, with next complete quotient $B>1$. Put

$$
r=(3q-P)/4,\qquad h=\lfloor4u/q\rfloor,\qquad
s=4u-hq,\qquad r_0=3u-P_0-hr .
$$

Then $0\le h<4$ and $0<s<q$ since $q$ is odd, $q\ge Q\ge3$, and $\gcd(u,q)=1$. We have $rs-qr_0=qP_0-Pu=\pm1$ and

$$
\xi=\frac{rD+r_0}{qD+s},\qquad D=4B+h .
$$

Thus $r/q$ is a convergent, with next digit $d=\lfloor D\rfloor\ge4+h$.

**Reverse.** Start with a convergent $r/q$ of $\xi$ satisfying $Q\mid q$ and $q$ odd. Write $r_0/s$ for its predecessor and $D$ for its next complete quotient. Recover

$$
h=[-sq]_4,\qquad u=(s+hq)/4,\qquad
P=3q-4r,\qquad P_0=3u-r_0-hr .
$$

Here $q^{-1}\equiv q\pmod4$, so $u$ is an integer with $0<u<q$. The determinant calculation reverses. If $d=\lfloor D\rfloor\ge4+h$, then $B=(D-h)/4>1$ and substitution gives $y=(PB+P_0)/(qB+u)$. This proves the desired return, with both constructions inverse to each other.

**Use only consecutive denominators.** Since $q_+=dq+s$, we have $\rho=[q q_+]_4=[d-h]_4$. Writing $d-h=\rho+4k$ gives $d-\rho=h+4k$. Hence

$$
d\ge4+h\quad\Longleftrightarrow\quad
d\ge4+\rho\quad\Longleftrightarrow\quad q_+>(4+\rho)q.
$$

The final strict inequality uses $0<s<q$. Equality of the digit to its threshold must be accepted.

## 4. A separate scan of the logarithm

The [streaming scan](cusp_scan.c) uses the certified input digits and propagates only the four auxiliary denominator recurrences modulo $M$. It never computes the original columns. For $Q=4{,}849{,}845$ the [output](cusp-results.txt) gives the following complete list through $i=2^{25}$. Denominator entries are residues modulo $19{,}399{,}380$.

| Original $i$ | Target | Auxiliary $j$ | Previous | Current | Next if needed |
|---:|---|---:|---:|---:|---:|
| 8,468,215 | $(0,1)$ | 8,469,153 | 17,552,179 | 14,549,535 | 7,852,489 |
| 11,386,189 | $(3,5)$ | 11,386,186 | 12,830,633 | 0 | — |
| 20,961,731 | $(5,3)$ | 20,961,731 | 5,242,607 | 0 | — |

The first slope gives digit 118 against threshold 7. At depth 17 the scan gives 39 matches across the four rows. Through 23 it gives zero matches in the same finite sample. At $i=15{,}845{,}806$ on the first row the digit equals the threshold 5.

**Synchronizing the first row.** Write $S(x)=\left(\begin{smallmatrix}x&1\\1&0\end{smallmatrix}\right)$, $F_i=S(a_1)\cdots S(a_i)$ for the input $y$, and $G_j$ for the product through digit $j$ of the output $\xi$, including its initial zero. Use identity matrices for empty products. Maintain only

$$
R=G_j^{-1}
\begin{pmatrix}-1&3\\0&4\end{pmatrix}
F_i .
$$

Read one input digit by multiplying on the right by $S(a_i)$. The unconsumed input complete quotient ranges over $(1,\infty)$, so the remaining output lies between the two endpoint images under $R$. Export a digit $d$ exactly when this open interval lies inside $(d,d+1)$, allowing endpoint equality. Then multiply on the left by $S(d)^{-1}$ and repeat. A zero endpoint denominator gives an unbounded interval and stops export for this input step. The determinant has magnitude four throughout. The code checks arithmetic bounds before matrix products.

At a first-row hit the forward identities give exactly

$$
R=\begin{pmatrix}4&h\\0&1\end{pmatrix}
$$

after reading input $i$ and exporting through $j$. Indeed for every remaining input $B>1$ the output after that prefix is $4B+h$. Thus the whole prefix through $j$ is forced and the next digit is not forced. Every shorter prefix has bounded next digit on that cylinder, so the export loop reaches exactly this state. Conversely this matrix identity recovers the forward columns by multiplication. The scan requires agreement between this marker with $Q\mid q$ and odd $q$, and the two-denominator test when the next output digit arrives. An unresolved marker at the input cutoff fails the scan. This ensures the count covers exactly the requested input indices even though the two expansions have different lengths.

Using the [certified digits](DIGITS.md) from [FORCING §4](FORCING.md), run

~~~sh
python -m unittest -v test_cusps
cc -O3 -std=c17 cusp_scan.c -o cusp_scan
./cusp_scan < digits.txt | diff -u cusp-results.txt -
cc -O3 -std=c17 -DODD_PRODUCT=255255 cusp_scan.c -o cusp17
./cusp17 < digits.txt
cc -O3 -std=c17 -DODD_PRODUCT=111546435 cusp_scan.c -o cusp23
./cusp23 < digits.txt
~~~

The [small tests](test_cusps.py) use rational enclosures to check all four slopes directly, compare the scan at $Q=3$ against the original columns, and exercise a cutoff with an unresolved marker. The finite tests give no recurrence estimate as $Q$ grows.
