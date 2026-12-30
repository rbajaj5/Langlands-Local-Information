# Forcing a return with one forbidden line per prime

**All four auxiliary continued fractions separately force a pass through 17**, even if the incoming denominator residues are unknown. For the direction $(5,3)$ just 21 selected positions suffice. Each of the 21 is necessary within that selection. The general lower bound here is 15 positions.

At 19 the four streams still detect the four known actual returns. **None** has enough eligible positions in this prefix to force a pass for every incoming state. The question at unbounded depth remains open here.

[Computed results](cover-results.txt) · [Events through 17](cover-17.txt) · [Events through 19](cover-19.txt) · [Stream verifier](ray_stream.c) · [Cover verifier](ray_cover.py) · [Tests](test_ray_cover.py)

## 1. Exact test with unknown incoming residues

Fix a prime cutoff $z\ge5$, $Q=\prod_{3\le p\le z}p$ over primes, $M=4Q$. Use one row of [CANCELLATION §1](CANCELLATION.md). The directions in order are $(0,1),(3,1),(5,3),(3,5)$. Each row has its own auxiliary slope $\xi=(c-y)/M$. Count its integer part as digit zero, and write

$$
v_i=(R_i,N_i),\qquad v_{-1}=(1,0),\quad v_0=(0,1),\quad
v_i=v_{i-2}+a_i v_{i-1}\quad (i\ge1).
$$

We use positions $i\ge2$ so the actual denominator exceeds 1. A position is **eligible** if $a_{i+1}\ge M$ and **full** if $a_{i+1}\ge2M-1$.

Represent a possible incoming denominator row by the linear functional $\lambda=(u,v)$ modulo $M$ with $\gcd(u,v,M)=1$. At a position put $s=\lambda v_{i-1}$ and $n=\lambda v_i$. The [exact partial-quotient test](ULTRAFILTER.md) for this state asks for $n$ invertible modulo $M$ and

$$
a_{i+1}\ge M+h,\qquad h=(-s/n\bmod M)\in[0,M).
$$

The actual state is $(0,1)$. Any primitive functional can occur as the bottom row of a matrix of determinant 1 modulo $M$ by Bézout. Multiplying it by a unit leaves the test unchanged. A **universal cover** means every primitive functional passes at some position. The position can vary with the functional. This is stronger than success from the actual state. It concerns one auxiliary stream at a time. [FORCING](FORCING.md) instead changes the starting frame of the original digits and permits any of four targets.

**Theorem.** A collection of eligible positions forces a pass for every state exactly when the following union is the entire projective line over $\mathbb Z/M$.

$$
\bigcup_i\left\{[v_{i-1}+h v_i]\ \middle|\ 0\le h\le\min(M-1,a_{i+1}-M)\right\}.
$$

Here $[w]$ identifies a primitive column up to multiplication by a unit. Such lines are exactly the kernels of primitive functionals. Indeed a primitive row can be completed to an invertible matrix, and conversely the determinant with a primitive column is such a functional. If the kernel contains $v_{i-1}+hv_i$, it cannot contain $v_i$ modulo any prime dividing $M$, since the two columns have determinant $\pm1$. Thus $n$ is a unit and $h$ is exactly the required residue. Conversely a pass puts that column in the kernel. For fixed $i$ different $h$ in the indicated range give distinct lines, by taking coordinates in the adjacent basis. This proves the theorem.

Changing the incoming frame acts on all the lines by the same invertible matrix. Consequently a covering word of digits forces a pass wherever it occurs in that auxiliary stream, provided the tested denominators exceed 1.

## 2. Why keeping the prime matters

For full positions every $h$ is allowed. For each prime dividing $M$ choose one line $L_p$ in $\mathbb P^1(\mathbb F_p)$. A collection of full positions forces a pass exactly when

$$
\text{for every tuple }(L_p)_p\text{ there is an }i
\text{ with }[v_i]_p\ne L_p\text{ for every }p\mid M.
$$

Indeed $L_p$ is the kernel of $\lambda$ modulo $p$. Any tuple is realized by the Chinese remainder theorem, with either lift of the line modulo 2 to a line modulo 4. The two lifts agree on whether $n$ is odd. Partial positions can distinguish the lifts by the threshold on $h$.

The earlier [graph test](CANCELLATION.md) at $J=1$ joins two vertices only when their columns are distinct projective lines at **every** prime. Coloring by the line modulo 2 then always gives at most three colors. That test cannot force a pass through 5 at $J=1$. In the present test, every vertex blamed on one prime $p$ must lie in one common line **at that very prime**. Arbitrary proper colorings need not satisfy this condition.

The full-position test uses only equality of local labels. It can be verified without the leading digits before the selected positions. For $i<j$,

$$
[v_i]_p=[v_j]_p\quad\Longleftrightarrow\quad
p\mid K(a_{i+2},\ldots,a_j),
$$

since the intervening continuant is $|\det(v_i,v_j)|$ by the recurrence, starting at 1 for consecutive indices. The events files supply the columns directly.

### A lower bound, even allowing partial positions

For a finite set $S$ of primes put

$$
f(\varnothing)=1,\qquad
f(S)=\max_{p\in S}\left(f(S\setminus\{p\})+
\left\lceil\frac{f(S\setminus\{p\})}{p}\right\rceil\right).
$$

Every universal cover needs at least $f(S)$ eligible positions when $S$ is the set of prime factors of $M$. To prove this, first relax all eligible positions to full ones. Among $m$ positions an adversary can rule out at least $\lceil m/(p+1)\rceil$ by choosing a largest class at $p$. The remainder must still force success against every choice at the other primes. By induction $\lfloor mp/(p+1)\rfloor\ge f(S\setminus\{p\})$. Solving for $m$ and taking the maximum proves the bound.

| Last prime | 5 | 7 | 11 | 13 | 17 | 19 | 23 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Necessary positions | 5 | 7 | 9 | 12 | 15 | 17 | 21 |

The bound is sharp at 5. In row 0 with $M=60$, positions $93,156,171,456,606$ have next digits $159,1165,503,144,225$. The [small test](test_ray_cover.py) checks all 72 local assignments using those five positions. The four-position example in [CANCELLATION](CANCELLATION.md) uses the different modulus $L=120$ and allows a factor of 2 in the denominator.

## 3. The actual logarithm

Start with the certified first $2^{26}$ positive digits of $\theta=\log_3 2$. Transform the resulting interval separately for each row. The resulting streams have slightly different lengths. All indices in the following tables are **auxiliary convergent indices**. At index $i$ the test reads digit $i+1$.

### Through 17

There are $3\cdot4\cdot6\cdot8\cdot12\cdot14\cdot18=1,741,824$ local line assignments, or $3,483,648$ projective states after lifting at 2.

| Direction | Eligible | Full | Actual passes | Minimum passes using full only | Minimum passes using all eligible |
|---|---:|---:|---:|---:|---:|
| $(0,1)$ | 86 | 42 | 14 | 1 | 3 |
| $(3,1)$ | 94 | 53 | 26 | 2 | 3 |
| $(5,3)$ | 82 | 42 | 19 | 2 | 4 |
| $(3,5)$ | 93 | 48 | 25 | 2 | 4 |

For each state take its first passing index, then maximize over states. These are the **sharp last indices needed** in the respective prefixes, with a witness functional attaining each maximum for the exact test.

| Direction | Full only | Exact test | Witness $(u,v)$ for exact test |
|---|---:|---:|---|
| $(0,1)$ | 65,101,031 | 48,451,736 | $(619906,800941)$ |
| $(3,1)$ | 51,289,779 | 50,039,072 | $(118405,148751)$ |
| $(5,3)$ | 56,611,131 | 42,146,072 | $(804441,916246)$ |
| $(3,5)$ | 48,813,007 | 35,187,168 | $(1,664297)$ |

### A smaller certificate for $(5,3)$

The following 21 full positions already force a pass through 17. The list was found by deleting positions from the full set and checking what remained.

~~~text
281999    1204805   7061938   7556578   7668804   7958241   18057715
19276807  35274874  37611942  38582921  39962778  40209389  42748156
44727082  47829934  55139807  56611131  63720527  63745074  65904012
~~~

For each local assignment the verifier intersects seven bit masks. Each 1 bit identifies a position outside the seven forbidden classes. Every intersection is nonempty, and every one of the 21 singleton masks occurs. Thus the certificate is irredundant. A different certificate could be smaller. The minimum for this stream lies between 15 and 21 inclusive.

### Through 19

| Direction | Eligible | Full | Actual passes |
|---|---:|---:|---:|
| $(0,1)$ | 6 | 3 | 2 |
| $(3,1)$ | 4 | 1 | 0 |
| $(5,3)$ | 3 | 2 | 1 |
| $(3,5)$ | 6 | 3 | 1 |

Each row falls short of the lower bound of 17. No subset of its scanned positions can give a universal cover. The actual state still passes four times in total, as in the [original-column calculation](THRESHOLD.md). Adding the eligible counts across rows would conflate four different digit streams.

## 4. Reproduction and audit

A quick verification from the checked-in event lists takes Python 3.10+ with assertions enabled.

~~~sh
set -e
python3 ray_cover.py > checked.txt
diff -u cover-results.txt checked.txt
python3 -m unittest -v test_ray_cover
~~~

For an independent regeneration, first produce and check the digest of the input digits using [LOG_RETURN §5](LOG_RETURN.md). Then run

~~~sh
cc -O3 -std=c17 -Wall -Wextra -pedantic ray_stream.c -o ray_stream
for z in 17 19
do
    ./ray_stream "$z" < digits.txt > "events-$z.txt"
    diff -u "cover-$z.txt" "events-$z.txt"
done
~~~

**Stream verification.** The [C program](ray_stream.c) uses the input digits directly. After the prefix $1,1,1,2$ the original previous and current columns are $(2,3),(5,8)$. Transform these to $(P_0,q_0),(P,q)$ in the chosen row. For the remaining complete quotient $t>1$ the auxiliary value is

$$
\frac{(cq-P)t+(cq_0-P_0)}{Mqt+Mq_0}.
$$

The program stores the two endpoint columns $(a,c'),(b,d)$ of this fractional linear map at infinity and 1. Consuming a digit $k$ replaces $t$ by $k+1/t'$ and replaces the endpoints $U,V$ by $(k-1)U+V,kU+V$. When both denominators are positive and the endpoint floors agree, monotonicity gives the common output digit. Subtract that digit at both endpoints and invert. An endpoint at infinity or disagreement of floors waits for another input digit. Stopping there certifies a prefix and need not extract every decidable boundary digit. Overflow in the endpoint arithmetic stops the program. The modular column updates use reduced digits and the supported moduli have square below $2^{64}$.

Each event line records the row, index $i$, next digit, and the four components of $v_{i-1},v_i$ reduced modulo $M$. The last line gives the input count and four emitted lengths including the initial zero. Positions 0 and 1 are excluded by convention throughout. The small tests compare every event and emitted length to direct Euclidean expansion of rational endpoints, and compare the projective calculation to brute force over primitive rows.

**Cover verification.** The [Python program](ray_cover.py) first intersects the full-position masks for each tuple. When checking both lifts at 2 it may skip a branch if the full positions alone already give at least the best minimum found and a first pass no later than the latest first pass found. Adding partial positions can only increase the count and move the first pass earlier. The same rule permits early termination inside a lift. The output includes a witness for each exact last index.

## 5. What remains

Universal covers at unbounded cutoffs in any choice of rows would imply that one fixed direction returns at unbounded depths, by the pigeonhole principle. The converse is not needed and is not claimed. Even the number of eligible positions required by §2 has not been established for these moving slopes at arbitrarily large cutoffs. At 19 we see concretely why failure of a universal certificate does not rule out an actual return.
