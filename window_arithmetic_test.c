/* Compile this file instead of window_weights.c with the same build flags.
 * Compare the selected arithmetic implementation with standard C division.
 * The checks also run with NDEBUG. */
#define main verifier_main
#include "window_weights.c"
#undef main

static uint64_t sample(void)
{
    static uint64_t state = UINT64_C(0x372e17a2b);
    state ^= state << 13;
    state ^= state >> 7;
    state ^= state << 17;
    return state;
}

static void check_reduce(uint64_t x, int p)
{
    uint64_t m = (uint64_t)p;
    int expected = (int)(x % m);
    uint64_t reciprocal = reciprocal_for(p);
    int loose = loose_product(x, p, reciprocal);
    if (loose != expected && loose != expected + p) {
        fprintf(stderr, "invalid intermediate residue for %" PRIu64 " mod %d\n", x, p);
        exit(EXIT_FAILURE);
    }
    int got = reduce_product(x, p, reciprocal);
    if (got != expected) {
        fprintf(stderr, "reduce(%" PRIu64 ", %d) returned %d, expected %d\n",
                x, p, got, expected);
        exit(EXIT_FAILURE);
    }
}

static void check_power(int a, int n, int p)
{
    /* Left-to-right binary expansion, including the exponent-zero case. */
    int64_t expected = 1;
    for (int bit = 1 << 25; bit; bit >>= 1) {
        expected = expected * expected % p;
        if (n & bit) expected = expected * a % p;
    }
    int got = power(a, n, p);
    if (power((int64_t)a + p, n, p) != expected) {
        fprintf(stderr, "power mismatch for redundant residue mod %d\n", p);
        exit(EXIT_FAILURE);
    }
    if (got != expected) {
        fprintf(stderr, "power(%d, %d, %d) returned %d, expected %" PRId64 "\n",
                a, n, p, got, expected);
        exit(EXIT_FAILURE);
    }
}

/* Compare to a division-only, quadratic reference. Two primitive columns
 * define the same direction iff their determinant vanishes modulo q. */
static int direct_maximum(const Word *w, int q)
{
    int64_t x[COLUMNS] = {1, 0}, y[COLUMNS] = {0, 1};
    int best = 1;
    for (int j = 0; j < w->length + 2; ++j) {
        if (j >= 2) {
            x[j] = (x[j-2] + w->digit[j-2]*x[j-1]) % q;
            y[j] = (y[j-2] + w->digit[j-2]*y[j-1]) % q;
        }
        int count = 1;
        for (int i = 0; i < j; ++i)
            if ((x[i]*y[j] - x[j]*y[i]) % q == 0) ++count;
        if (count > best) best = count;
    }
    return best;
}

static void check_directions(void)
{
    const int powers[][2] = {
        {1,1}, {3,3}, {9,3}, {25,5}, {49,7}, {125,5}, {127,127},
        {65537,65537}, {14348907,3}, {33535681,5791}, {33554393,33554393}
    };
    Counter counter = {0};
    for (int k = 0; k < 20; ++k) {
        Word w = {0};
        w.length = k == 0 ? 1 : k < 4 ? MAX_DIGITS : 35 + k;
        for (int j = 0; j < w.length; ++j) {
            if (k < 2) w.digit[j] = 1;
            else if (k == 2) w.digit[j] = INT32_MAX;
            else w.digit[j] = 1 + (int)(sample() % INT32_MAX);
        }
        for (size_t i = 0; i < sizeof powers/sizeof powers[0]; ++i) {
            int q = powers[i][0], r = powers[i][1];
            int expected = direct_maximum(&w, q);
            if (maximum(&counter, &w, q, r) != expected ||
                (k < 2 && fibonacci_maximum(w.length+2, q) != expected)) {
                fprintf(stderr, "Direction mismatch in word %d modulo %d\n", k, q);
                exit(EXIT_FAILURE);
            }
        }
    }
}

int main(void)
{
    check_directions();
    const int fixed[] = {3, 5, 7, 9, 11, 25, 27, 81, 257, 65535, 65537,
                         262143, 262145, 14348907, 33554431, 67108863};
    const size_t count = sizeof fixed / sizeof fixed[0];
    const uint64_t top = (UINT64_C(1) << 63) - 1;
    for (size_t i = 0; i < count + 65536; ++i) {
        int p = i < count ? fixed[i] : 3 + 2*(int)(sample() % 33554431);
        uint64_t m = (uint64_t)p;
        /* Include exact multiples where the reciprocal estimate rounds low. */
        uint64_t last = top - top % m;
        uint64_t values[] = {0, 1, m-1, m, m+1, (m-1)*(m-1), last-1,
                             last, last == top ? top : last+1, top, sample() & top};
        for (size_t j = 0; j < sizeof values / sizeof values[0]; ++j)
            check_reduce(values[j], p);
        check_power(0, 0, p);
        check_power(0, p-1, p);
        check_power(p-1, p-2, p);
        check_power(2, p-1, p);
        int a = (int)(sample() % m);
        int n = (int)(sample() % m);
        check_power(a, n, p);
    }
    puts("Arithmetic cross-check passed.");
    return EXIT_SUCCESS;
}
