# Certifying long prefixes of the continued fraction of log₃ 2

[certified_cf.c](certified_cf.c) uses only integer arithmetic. It computes the positive digits of the ordinary continued fraction

$$
\log_3 2=[0;a_1,a_2,\ldots].
$$

Each output word comes with an exact check on the whole prefix. A failed check stops the program before it writes any digits. Certification applies only to the requested finite prefix.

## Reproduction

Use a C17 compiler, 64-bit unsigned long and the GMP development library. From the repository root run

~~~sh
cc -O3 -std=c17 certified_cf.c -lgmp -o certified_cf
./certified_cf 65536 > digits.txt
python - <<'PY'
from oscillation import convergents
with open("digits.txt") as f:
    assert list(map(int, f.read().split())) == convergents(65536)[0][1:]
PY
~~~

The argument is the number $N$ of digits. Standard output is $a_1,\ldots,a_N$ separated by spaces, omitting $a_0=0$. Standard error reports the number of certified digits and the bit length of the last denominator. Adding the optional compiler flag -fopenmp computes the three logarithms in parallel on three threads. The same option parallelizes large matrix products on up to four threads.

## Three logarithms with small rational arguments

Put $B=\lfloor7N/2\rfloor+256$. For $m=31,49,161$ take $r=9,11,14$ respectively, so $q=m^2>2^r$. Set $n=\lceil B/r\rceil$ and compute

$$
L_m=\left\lfloor\frac{2^{B+1}}{m}\sum_{j=0}^{n-1}\frac1{(2j+1)q^j}\right\rfloor.
$$

The identity $2\operatorname{atanh}(1/m)=\ln((m+1)/(m-1))$ and a geometric tail give

$$
0<\ln\frac{m+1}{m-1}-\frac2m\sum_{j=0}^{n-1}\frac1{(2j+1)q^j}
<\frac{2q^{-n}}{m(1-1/q)}<2^{-B}.
$$

Hence $L_m<2^B\ln((m+1)/(m-1))<L_m+2$. The logarithms are those of $16/15$, $25/24$ and $81/80$. Factoring the three arguments gives the exact identities

$$
(16/15)^7(25/24)^5(81/80)^3=2,
\qquad
(16/15)^{11}(25/24)^8(81/80)^5=3.
$$

Set $x=11L_{31}+8L_{49}+5L_{161}$ and $y=7L_{31}+5L_{49}+3L_{161}$. Since all coefficients are positive,

$$
\frac{x}{y+30}<\frac{\ln 3}{\ln 2}<\frac{x+48}{y}.
$$

The program evaluates each sum by binary splitting. On $[a,b)$ put $D=\prod_{j=a}^{b-1}(2j+1)$ and $T=D\sum_{j=a}^{b-1} q^{b-1-j}/(2j+1)$. Splitting at $h$ gives $D=D_LD_R$ and $T=q^{b-h}T_LD_R+D_LT_R$. At the root the required floor is one integer division of $2^{B+1}T$ by $m q^{n-1}D$.

## Guess quickly, verify exactly

For positive candidate digits form

$$
F=\prod_{i=1}^N\begin{pmatrix}a_i&1\\1&0\end{pmatrix}
$$

in increasing order. A recursive Euclidean algorithm estimates a first half from leading bits, applies its inverse matrix to the current pair, then estimates the second half. The program may discard low bits during this search. No error estimate for these guesses enters the proof.

Since $\det F=(-1)^N$, the inverse matrix is integral. Apply it to both $(x,y+30)^t$ and $(x+48,y)^t$. Require each resulting pair $(u,v)$ to satisfy $u>v>0$. Both inequalities are linear, so the entire cone between the endpoint rays also passes. For a ratio in this cone the continued fraction has prefix $[a_1;\ldots,a_N,\ldots]$ because the remaining complete quotient $u/v$ exceeds one. In particular the reciprocal of $\log_3 2$ has this prefix, proving the claimed digits after the leading zero. The upper left entry of $F$ is the denominator of $[0;a_1,\ldots,a_N]$.

The chosen precision is a search parameter. If no candidate passes, the program makes no claim about those digits.
