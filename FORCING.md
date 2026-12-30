# How far do the actual digits force the four rays?

For $\theta=\log_3 2$ the first **31,867,017 digits** after zero force a return through prime 17 from *every* starting matrix of determinant $+1$ or $-1$. This length is sharp for prefixes of this digit stream. On the actual trajectory the longer sample of $2^{25}$ convergents contains **three** returns through 19 and none through 23.

**The unbounded-depth problem remains open here.** A word forcing returns at one fixed modulus does not force them at larger moduli. We give an [equivalent test using two denominators](MEDIANT.md), [a sufficient binary-word condition and quantitative bounds](BINARY.md), and [a 2-adic obstruction to a direct logarithm approximation](PADE.md).

## 1. The exact threshold on the real trajectory

Use the ordinary convergent columns $v_i$ of $\theta$, numbered from $v_0=(0,1)$, with $i\ge1$ in the search. The [four-ray test](RAYS.md) requires $4\mid\ell_i+m_i$ and $Q_n\mid\det(v_i,w)$ for one common $w$. The first $33{,}554{,}432$ columns give the [following counts](rays-32-results.txt).

| Last prime | $(0,1)$ | $(3,1)$ | $(5,3)$ | $(3,5)$ | Union |
|---|---:|---:|---:|---:|---:|
| 13 | 200 | 174 | 183 | 170 | 727 |
| 17 | 6 | 11 | 8 | 14 | 39 |
| 19 | 1 | 0 | 1 | 1 | 3 |
| 23 | 0 | 0 | 0 | 0 | 0 |

For each hit let $P/q$ be the transformed convergent of $y$ from [ULTRAFILTER §3](ULTRAFILTER.md), with preceding denominator $u$. Write $M=4Q_n$, $\xi=(c-y)/M$, and let $a$ be the digit of $\xi$ immediately after the corresponding convergent. The exact criterion is $a\ge M+h$. For the three depth-19 hits $M=19{,}399{,}380$.

| Index in $\theta$ | Direction | Threshold $M+h$ | Actual $a$ | Excess |
|---:|---|---:|---:|---:|
| 8,468,215 | $(0,1)$ | 34,913,630 | 573,476,311 | 538,562,681 |
| 11,386,189 | $(3,5)$ | 25,890,622 | 216,066,752 | 190,176,130 |
| 20,961,731 | $(5,3)$ | 34,516,546 | 77,950,424 | 43,433,878 |

**Recovering these digits.** If $s$ is the preceding denominator in $\xi$ and $B=[a_{i+1};a_{i+2},\ldots]$ the complete quotient in the original expansion, then $s=Mu-hq$ and the next complete quotient in $\xi$ is $MB+h$. Consequently

$$
h=\lfloor Mu/q\rfloor,\qquad a=h+\lfloor MB\rfloor,\qquad a-(M+h)=\lfloor M(B-1)\rfloor.
$$

The forward expansions have the same tail at these indices. The backward denominator ratio starts at index 3 with $2/3,2/3,3/4,0$ respectively and updates by $x\mapsto1/(a_i+x)$. The [digit verifier](digit_witness.py) encloses each floor by rational continued-fraction endpoints, extending the word until the answer is unique. The [interval comparison](test_ultrafilter.py) also extracts the digits directly from small transformed expansions.

This calculation is conditional on already finding the column. In particular the excess formula cannot be used at an arbitrary index to deduce that the corresponding fraction of $\xi$ is a convergent. The [full table](digit-results.txt) includes all 39 returns through 17. The smallest excess there is 4,232 at index 23,196,421.

## 2. The prefix that forces a return

Fix $M=4\cdot3\cdot5\cdot7\cdot11\cdot13\cdot17=1{,}021{,}020$. A line modulo $M$ is a primitive pair up to unit scaling. The four target lines $W$ each have coordinate $(1,3)$ modulo 4 and their named direction at all odd factors, **including this adjustment for the first ray**.

Start with an arbitrary two-column matrix $F$ over $\mathbb Z/M$ of determinant $\sigma=\pm1$. Append the actual digits $a_1,\ldots,a_L$ by right multiplying successively by

$$
S(a)=\begin{pmatrix}0&1\\1&a\end{pmatrix}.
$$

Only the newly produced columns count. At step $i$ the last column is $Fv_i$. Let $H_L$ be the lines missed by $v_1,\ldots,v_L$. Then a starting frame can avoid all targets through step $L$ exactly when

$$
F^{-1}W\subseteq H_L .
$$

Here $F^{-1}W$ denotes an ordered tuple of four lines. In particular the same digit word at a later location, even just modulo $M$, forces a hit if no such tuple exists. Every adjacent convergent frame has one of the two determinant signs.

**Finite theorem.** The [first-occurrence scan](frame_scan.c) has $6\cdot4\cdot6\cdot8\cdot12\cdot14\cdot18=3{,}483{,}648$ possible lines. There are 796 missing after 29,000,000 digits and 198 after $2^{25}$. The complete list of first hitting times of the surviving ordered tuples at the earlier cutoff is as follows. Several matrices can yield the same tuple.

| Determinant | First hitting times of surviving tuples |
|---|---|
| $+1$ | 29,368,459 · 29,774,478 · 30,016,915 · **31,867,017** |
| $-1$ | 29,068,508 · **29,904,953** |

Each tuple disappears when its first component line is visited, meaning the earliest visit among the four. Taking the maximum gives the exact forcing length. Explicit starting matrices attaining the last times are

$$
F_+=\begin{pmatrix}639732&795505\\650507&177483\end{pmatrix},
\qquad
F_-=\begin{pmatrix}60217&39148\\846937&848535\end{pmatrix}
\pmod M.
$$

These matrices also show that the preceding lengths fail. Allowing every invertible matrix without restricting its determinant changes the result. An ordered tuple for that larger group is still missing at the end of the sample, as shown in the [output](frame-results.txt).

## 3. Two checks of the finite theorem

The Chinese remainder theorem separates the seven local coordinates of a matrix subject to the same determinant sign. For an odd prime, encode a line $(x,y)$ by $x/y$ or label $p$ at infinity. Modulo 4 use $x/y$ when $y$ is odd and labels 4 and 5 for $(1,0)$ and $(1,2)$ respectively. Store the mixed-radix index with the mod-4 digit first.

**Cross-ratio enumeration.** Denote the ordered image by $(a,b,c,d)$. Its four lines must agree modulo 4. Modulo 3 they have $a=b=d\ne c$, and modulo 5 they have $a=c$ with $a,b,d$ distinct. At $p\ge7$ all four are distinct. Using any representatives and $[x,y]=\det(x,y)$, the original directions satisfy

$$
5[a,b][c,d]=4[a,c][b,d].
$$

Thus after choosing $a,b,c$ the fourth line is the line of $5[a,b]c-4[a,c]b$. Conversely any two ordered triples of distinct lines over a field are related by a unique projective map, so this determines exactly the possible fourth images.

For an ordered triple $x,y,z$ put $J(x,y,z)=[x,y][y,z][z,x]$. The quadratic character of $J_{\rm source}J_{\rm image}$ equals that of the determinant of the map. Each column scaling occurs twice, and the matrix contributes the cube of its determinant. Rescaling the matrix gives determinant $\sigma$ exactly when these characters agree with that of $\sigma$. Use the first three entries at $p\ge7$ and entries 1, 2, 4 at 5. Modulo 3 one can send two distinct lines to any two distinct lines with either sign by scaling a basis vector. The common line modulo 4 can be sent to any primitive line with either sign by extending to a basis.

The [first program](frame_check.py) enumerates all eligible triples among the missing lines, looks up the possible fourth entries and checks the characters. It also constructs the two matrices by local exhaustive search and CRT.

**Independent group enumeration.** The [second program](frame_audit.py) enumerates every local matrix with each determinant sign. It records the possible ordered images and intersects the allowed choices among the 796 missing lines one component at a time. This uses neither the cross ratio nor the quadratic character test. The two checks share the first-occurrence array. A [separate test](test_frames.py) compares the C scan with exact integer columns on a short prefix.

## 4. Reproduction

Use Python 3.10+, a C17 compiler and GMP with 64-bit unsigned long. Run in the repository root with assertions enabled. The [logarithm enclosure](DIGITS.md) verifies both endpoints before writing the digits.

~~~sh
python -m unittest -v
cc -O3 -std=c17 certified_cf.c -lgmp -o certified_cf
./certified_cf 33554432 > digits.txt
sha256sum digits.txt
python ultrafilter_check.py digits.txt | diff -u rays-32-results.txt -
python digit_witness.py digits.txt | diff -u digit-results.txt -
python mediant.py digits.txt | diff -u mediant-results.txt -
cc -O3 -std=c17 frame_scan.c -o frame_scan
./frame_scan < digits.txt > first.bin
python frame_check.py first.bin 29000000 | diff -u frame-results.txt -
python frame_audit.py first.bin
~~~

The last denominator has 57,446,064 bits. The SHA-256 digest of the space-separated positive digits including the terminal newline is

~~~text
afab7dfd477410a167cab6fc81c4f0532ec6bc291ece4abc15a2b593141f1dd9
~~~

The temporary array uses native-endian 32-bit unsigned integers. Generate and read it on the same machine. The last command should reproduce the two rows in §2.

**Remaining question.** A forcing block at arbitrarily large depths would suffice, even with a different starting index at each depth. For the fixed logarithm we have certified forcing through 17 and actual returns through 19. A direct search for the denominator pairs in [MEDIANT.md](MEDIANT.md) gives another approach. Neither finite calculation bounds the later prime tails or settles the infinite recurrence.
