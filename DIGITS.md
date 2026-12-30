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

The argument is the number $N$ of digits. Standard output is $a_1,\ldots,a_N$ separated by spaces, omitting $a_0=0$. Standard error reports the number of certified digits and the bit length of the last denominator. Adding the optional compiler flag -fopenmp computes the two logarithms in parallel on two threads.

## Two logarithms with small rational arguments

Put $B=4N+256$. For $m=5,7$ set $q=m^2$ and use $n=\lceil B/4\rceil,\lceil B/5\rceil$ respectively. Compute

$$
L_m=\left\lfloor\frac{2^{B+1}}{m}\sum_{j=0}^{n-1}\frac1{(2j+1)q^j}\right\rfloor.
$$

The identity $2\operatorname{atanh}(1/m)=\ln((m+1)/(m-1))$ and a geometric tail give

$$
0<\ln\frac{m+1}{m-1}-\frac2m\sum_{j=0}^{n-1}\frac1{(2j+1)q^j}
<\frac{2q^{-n}}{m(1-1/q)}<2^{-B}.
$$

Hence $L_m<2^B\ln((m+1)/(m-1))<L_m+2$. The logarithms are those of $3/2$ and $4/3$. With $x=2L_5+L_7$ and $y=L_5+L_7$ it follows that

$$
\frac{x}{y+4}<\frac{\ln 3}{\ln 2}<\frac{x+6}{y}.
$$

The program evaluates each sum by binary splitting. On $[a,b)$ put $D=\prod_{j=a}^{b-1}(2j+1)$ and $T=D\sum_{j=a}^{b-1} q^{b-1-j}/(2j+1)$. Splitting at $h$ gives $D=D_LD_R$ and $T=q^{b-h}T_LD_R+D_LT_R$. At the root the required floor is one integer division of $2^{B+1}T$ by $m q^{n-1}D$.

## Guess quickly, verify exactly

For positive candidate digits form

$$
F=\prod_{i=1}^N\begin{pmatrix}a_i&1\\1&0\end{pmatrix}
$$

in increasing order. A recursive Euclidean algorithm estimates a first half from leading bits, applies its inverse matrix to the current pair, then estimates the second half. The program may discard low bits during this search. No error estimate for these guesses enters the proof.

Since $\det F=(-1)^N$, the inverse matrix is integral. Apply it to both $(x,y+4)^t$ and $(x+6,y)^t$. Require each resulting pair $(u,v)$ to satisfy $u>v>0$. Both inequalities are linear, so the entire cone between the endpoint rays also passes. For a ratio in this cone the continued fraction has prefix $[a_1;\ldots,a_N,\ldots]$ because the remaining complete quotient $u/v$ exceeds one. In particular the reciprocal of $\log_3 2$ has this prefix, proving the claimed digits after the leading zero. The upper left entry of $F$ is the denominator of $[0;a_1,\ldots,a_N]$.

The chosen precision is a search parameter. If no candidate passes, the program makes no claim about those digits.
