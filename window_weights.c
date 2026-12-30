/* Exact medium-prime bounds for PROJECTIVE.md. ISO C17, standard library only.
 * Build with cc -O3 -std=c17 window_weights.c -o window_weights
 * Add -DWINDOW_X86_64 to select x86-64 inline assembly with GCC or Clang.
 * Add -fopenmp with an OpenMP 4.5 compiler to share work across CPU cores.
 * Input is the word count, then each length followed by its positive digits.
 * Output is the prime count and total rounded weight, then one total per word.
 */
#include <ctype.h>
#include <inttypes.h>
#include <limits.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>

enum {
    K = 1 << 16, R = 1 << 26, ROOT = 1 << 13, BLOCK = 1 << 15,
    DENSE_LIMIT = 1 << 16, MAX_WORDS = 16, MAX_DIGITS = 1022,
    COLUMNS = MAX_DIGITS + 2, TABLE_BITS = 11, SLOTS = 1 << TABLE_BITS
};
static const int64_t scale = INT64_C(1000000000000);
_Static_assert(INT_MAX >= INT32_MAX, "requires at least 32-bit int");
_Static_assert(ROOT * ROOT == R && K > ROOT, "sieve range");
_Static_assert(COLUMNS < SLOTS, "linear probing needs an empty slot");

typedef struct { int length, digit[MAX_DIGITS]; } Word;
typedef struct { int remaining, q, base; } Candidate;
typedef struct {
    int seen[SLOTS], key[SLOTS], count[SLOTS];
    uint32_t numerator[COLUMNS], unit[COLUMNS];
    int offset[COLUMNS];
    int generation; /* one per call, at most MAX_WORDS * (R/4) */
} Counter;

/* Shared input and weights are immutable once the sieve has finished. */
static Word words[MAX_WORDS];
static int64_t totals[MAX_WORDS], total_weight;
static int64_t small_weight[DENSE_LIMIT/2];
static int small_base[DENSE_LIMIT/2];
static int cases, prime_count;

/* All moduli passed here are odd and greater than one. The portable
 * build uses ordinary integer remainder with no reciprocal setup. */
#ifdef WINDOW_X86_64
#if !defined(__x86_64__) || !(defined(__GNUC__) || defined(__clang__))
#error "Use GCC or Clang on x86-64, or omit -DWINDOW_X86_64 for ISO C17"
#endif

static inline uint64_t reciprocal_for(int p)
{
    return UINT64_MAX / (unsigned)p;
}

/* For odd 1 < p < 2^26, m = floor(2^64/p). The high half of x*m
 * equals floor(x/p) or one less. Hence 0 <= x - high*p < 2p,
 * and taking just the low 32 bits of the subtraction is exact. */
static inline int loose_product(uint64_t x, int p, uint64_t reciprocal)
{
    /* MUL writes the unsigned 128-bit product into RDX:RAX. */
    uint64_t low, high;
    __asm__("mul{q %[m]| %[m]}"
            : "=a"(low), "=d"(high)
            : "a"(x), [m] "rm"(reciprocal)
            : "cc");
    uint32_t residue = (uint32_t)x - (uint32_t)high*(uint32_t)p;
    return (int)residue;
}

static inline int reduce_product(uint64_t x, int p, uint64_t reciprocal)
{
    int residue = loose_product(x, p, reciprocal);
    return residue >= p ? residue - p : residue;
}
#else
static inline uint64_t reciprocal_for(int p)
{
    (void)p;
    return 0;
}
static inline int reduce_product(uint64_t x, int p, uint64_t reciprocal)
{
    (void)reciprocal;
    return (int)(x % (unsigned)p);
}
#define loose_product reduce_product
#endif

static int power(int64_t a, int n, int p)
{
    const uint64_t reciprocal = reciprocal_for(p);
    int64_t result = 1;
    for (; n; n >>= 1) {
        if (n & 1) result = loose_product((uint64_t)(result*a), p, reciprocal);
        a = loose_product((uint64_t)(a*a), p, reciprocal);
    }
    /* Multiplication may return either representative in [0,2p). */
    return result >= p ? (int)result - p : (int)result;
}

/* Strip the full r-part of the residual. Test the r-part of the group
 * order independently by keeping every other prime power of p-1 intact. */
static void remove_factor(Candidate *c, int p, int r)
{
    int part = 1, d = p-1;
    do {
        part *= r;
        c->remaining /= r;
    } while (c->remaining % r == 0);
    while (part > 1 && power(2, d/r, p) == 1 && power(3, d/r, p) == 1) {
        d /= r;
        part /= r;
    }
    if (part > c->q) {
        c->q = part;
        c->base = r;
    }
}

/* Small q are common. Larger q share a fixed table instead of one record
 * per prime plus a sort. A cell contains q (25 bits), base (13 bits,
 * zero when q is prime) and the total weight (26 bits). For q=r^e
 * with e>=2, r <= sqrt(q) < 8192. Zero is an empty cell. */
enum { MAP_BITS = 19, CAPACITY = 1 << MAP_BITS, WEIGHT_BITS = 26, KEY_SHIFT = 39 };
#define WEIGHT_MASK ((UINT64_C(1) << WEIGHT_BITS) - 1)
static uint64_t sparse[CAPACITY];
static unsigned entries;

static bool add_weight(int p, const Candidate *c)
{
    int64_t value = (scale + p-2)/(p-1);
    if (c->q < DENSE_LIMIT) {
        small_base[c->q/2] = c->base;
        small_weight[c->q/2] += value;
        return true;
    }
    unsigned q = (unsigned)c->q;
    unsigned r = c->base == c->q ? 0u : (unsigned)c->base;
    if (q >= (1u << 25) || r >= (1u << 13)) return false;
    uint64_t key = ((uint64_t)q << KEY_SHIFT) | ((uint64_t)r << WEIGHT_BITS);
    uint32_t hash = (uint32_t)((uint64_t)q * UINT32_C(2654435761));
    unsigned pos = hash >> (32 - MAP_BITS);
    while (sparse[pos] && (sparse[pos] & ~WEIGHT_MASK) != key)
        pos = (pos+1) % CAPACITY;
    /* Retain at least one empty slot and fail before any weight can carry
     * into the key, even if the verifier's constants change. */
    if (!sparse[pos]) {
        if (entries == CAPACITY-1) return false;
        ++entries;
    }
    uint64_t sum = (sparse[pos] & WEIGHT_MASK) + (uint64_t)value;
    if (sum > WEIGHT_MASK) return false;
    sparse[pos] = key | sum;
    return true;
}

static int odd_part(int j)
{
    unsigned u = (unsigned)j;
    return j / (int)(u & (0u - u));
}

/* An odd-order subgroup is contained in the squares. Quadratic
 * reciprocity gives 2 and 3 both square exactly at p = +/-1 mod 24.
 * At -1 the squares have odd order. Only +1 needs a power test. */
static bool skip_prime(int p)
{
    if (p%24 == 23) return true;
    if (p%24 != 1) return false;
    int h = odd_part(p-1);
    return power(2, h, p) == 1 && power(3, h, p) == 1;
}

/* For the largest odd prime power r^e dividing p-1, the subgroup
 * retains that full power unless both generators raised to (p-1)/r
 * give one. In the usual full-power case q is already maximal. */
static bool project(int p, Candidate *c,
                    const int primes[], int count)
{
    if (c->remaining > c->q) c->base = c->q = c->remaining;
    if (c->base != 1) {
        int n = (p-1)/c->base;
        /* p > 2^16 gives 1 < 2^n < p if n <= 16. */
        if (n > 16 && power(2, n, p) == 1 && power(3, n, p) == 1) {
            /* The largest power lost a factor. Recompute all parts. */
            *c = (Candidate){odd_part(p-1), 1, 1};
            for (int i = 0; i < count && primes[i]*primes[i] <= c->remaining; ++i) {
                if (c->remaining % primes[i] == 0) remove_factor(c, p, primes[i]);
            }
            if (c->remaining > 1) remove_factor(c, p, c->remaining);
        }
    }
    return add_weight(p, c);
}

static bool sieve(void)
{
    static Candidate buf[BLOCK];
    static unsigned char composite[BLOCK];
    static int primes[ROOT/2];
    int count = 0;
    for (int r = 3; r < ROOT; r += 2) {
        bool prime = true;
        for (int i = 0; i < count && primes[i]*primes[i] <= r; ++i) {
            if (r % primes[i] == 0) {
                prime = false;
                break;
            }
        }
        if (prime) primes[count++] = r;
    }

    /* p = 2j+1. Mark composites at j = (r-1)/2 mod r. The surviving
     * p have r dividing p-1 exactly at indices j = 0 mod r. */
    for (int lo = K/2; lo < R/2; lo += BLOCK) {
        int hi = lo + BLOCK < R/2 ? lo + BLOCK : R/2;
        for (int j = lo; j < hi; ++j) {
            composite[j-lo] = 0;
            buf[j-lo] = (Candidate){1, 1, 1};
        }
        for (int i = 0; i < count; ++i) {
            int r = primes[i], first = lo + ((r-1)/2 + r - lo%r) % r;
            if (r*r >= 2*hi) break;
            for (int j = first; j < hi; j += r)
                composite[j-lo] = 1;
        }
        /* The product of sieved factors divides j. For each r^k
         * dividing j, contribute exactly one copy of r. */
        for (int i = 0; i < count; ++i) {
            int r = primes[i];
            if (r*r >= hi) break;
            for (int q = r; ; q *= r) {
                for (int j = ((lo+q-1)/q)*q; j < hi; j += q) {
                    Candidate *c = &buf[j-lo];
                    c->remaining *= r;
                    if (q > c->q) {
                        c->q = q;
                        c->base = r;
                    }
                }
                if (q > (hi-1)/r) break;
            }
        }
        for (int j = lo; j < hi; ++j) {
            if (composite[j-lo]) continue;
            ++prime_count;
            int p = 2*j+1;
            if (skip_prime(p)) continue;
            Candidate *c = &buf[j-lo];
            /* The leftover is 1 or prime. Two factors >= sqrt(hi)
             * would have product >= hi > j. */
            c->remaining = odd_part(j) / c->remaining;
            if (!project(p, c, primes, count)) return false;
        }
    }
    return true;
}

/* If d_j is the chosen unit coordinate and t_j the other one,
 * use t_j times all d_i with i!=j. This multiplies all normalized
 * labels by the same unit, preserving equality in each chart. */
static int maximum(Counter *c, const Word *w, int q, int r)
{
    int n = w->length + 2;
    if (q == 1) return n;
    /* A fresh tag per word and modulus avoids clearing the probe table. */
    int tag = ++c->generation;
    const uint64_t reciprocal = reciprocal_for(q);
    /* Non-reduced coordinates up to 2^32-1 fit in the tables. A positive
     * signed 32-bit digit times such a value plus another coordinate is
     * below 2^63. Prefix and suffix products stay below 2^58. */
    uint64_t a = 1, b = 0, x = 0, y = 1;
    uint64_t prefix = 1;
    for (int j = 0; j < n; ++j) {
        if (j >= 2) {
            uint64_t digit = (unsigned)w->digit[j-2];
            uint64_t nx = a + digit*x, ny = b + digit*y;
            if ((nx | ny) > UINT32_MAX) {
                nx = (unsigned)loose_product(nx, q, reciprocal);
                ny = (unsigned)loose_product(ny, q, reciprocal);
            }
            a = x; b = y; x = nx; y = ny;
        }
        uint32_t u = j == 0 ? 1 : (uint32_t)x, v = j == 0 ? 0 : (uint32_t)y;
        int next = loose_product(prefix*v, q, reciprocal);
        /* For prime q the prefix is a unit, so prefix*v tests v itself. */
        bool swap = q == r ? (next == 0 || next == q) : v % (unsigned)r == 0;
        if (swap) next = loose_product(prefix*u, q, reciprocal);
        c->numerator[j] = (unsigned)loose_product(prefix*(swap ? v : u), q, reciprocal);
        c->unit[j] = swap ? u : v;
        c->offset[j] = swap ? q : 0;
        prefix = (unsigned)next;
    }
    uint64_t suffix = 1;
    int best = 0;
    for (int j = n-1; j >= 0; --j) {
        int value = reduce_product(suffix*(unsigned)c->numerator[j],
                                   q, reciprocal) + c->offset[j];
        suffix = (unsigned)loose_product(suffix*(unsigned)c->unit[j], q, reciprocal);
        uint32_t hash = (uint32_t)((uint64_t)value * UINT32_C(2654435761));
        unsigned pos = hash >> (32 - TABLE_BITS);
        while (c->seen[pos] == tag && c->key[pos] != value)
            pos = (pos+1) % SLOTS;
        if (c->seen[pos] != tag) {
            c->seen[pos] = tag;
            c->key[pos] = value;
            c->count[pos] = 0;
        }
        if (++c->count[pos] > best) best = c->count[pos];
    }
    return best;
}

/* For an all-ones word, two columns j steps apart have determinant
 * +/-F_j. At the first zero modulo q the shift is scalar and invertible,
 * so the direction sequence repeats with precisely that period. */
static int fibonacci_maximum(int n, int q)
{
    if (q == 1) return n;
    int x = 0, y = 1;
    for (int j = 1; j < n; ++j) {
        if (!y) return 1 + (n-1)/j;
        int z = x+y;
        x = y;
        y = z >= q ? z-q : z;
    }
    return 1;
}

static void sum_weights(void)
{
    bool ones[MAX_WORDS] = {false};
    for (int i = 0; i < cases; ++i) {
        ones[i] = true;
        for (int j = 0; j < words[i].length; ++j)
            if (words[i].digit[j] != 1) { ones[i] = false; break; }
    }
    /* The tables are read-only here. Each worker owns a counter and
     * local integer totals. The final sums fit in int64_t in any order. */
#ifdef _OPENMP
#pragma omp parallel reduction(+:total_weight,totals[:MAX_WORDS])
#endif
    {
        Counter counter = {0};
#ifdef _OPENMP
#pragma omp for schedule(static,1024)
#endif
        for (int j = 0; j < DENSE_LIMIT/2 + CAPACITY; ++j) {
            int q, r;
            int64_t weight;
            if (j < DENSE_LIMIT/2) {
                weight = small_weight[j];
                if (!weight) continue;
                q = 2*j+1;
                r = small_base[j];
            } else {
                uint64_t slot = sparse[j - DENSE_LIMIT/2];
                if (!slot) continue;
                weight = (int64_t)(slot & WEIGHT_MASK);
                q = (int)(slot >> KEY_SHIFT);
                r = (int)((slot >> WEIGHT_BITS) & 8191u);
                if (!r) r = q;
            }
            total_weight += weight;
            for (int i = 0; i < cases; ++i) {
                int hits = ones[i] ? fibonacci_maximum(words[i].length+2, q)
                                   : maximum(&counter, &words[i], q, r);
                totals[i] += weight * hits;
            }
        }
    }
}

/* Parse bounded positive decimals without overflowing on long input. */
static bool read_positive(int *out, int limit)
{
    int ch, value = 0;
    do { ch = getchar(); } while (isspace(ch));
    if (ch == '+') ch = getchar();
    while (ch >= '0' && ch <= '9') {
        int digit = ch - '0';
        if (value > limit/10 || (value == limit/10 && digit > limit%10))
            return false;
        value = value*10 + digit;
        ch = getchar();
    }
    if (!value || (ch != EOF && !isspace(ch)) || ferror(stdin)) return false;
    *out = value;
    return true;
}

int main(void)
{
    if (!read_positive(&cases, MAX_WORDS)) return EXIT_FAILURE;
    for (int i = 0; i < cases; ++i) {
        Word *w = &words[i];
        if (!read_positive(&w->length, MAX_DIGITS)) return EXIT_FAILURE;
        for (int j = 0; j < w->length; ++j)
            if (!read_positive(&w->digit[j], INT32_MAX)) return EXIT_FAILURE;
    }

    if (!sieve()) {
        fputs("Prime weight table exceeded its bounds\n", stderr);
        return EXIT_FAILURE;
    }
    sum_weights();
    printf("%d %" PRId64 "\n", prime_count, total_weight);
    for (int i = 0; i < cases; ++i) printf("%" PRId64 "\n", totals[i]);
    return fflush(stdout) == EOF || ferror(stdout) ? EXIT_FAILURE : EXIT_SUCCESS;
}
