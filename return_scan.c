/* Local divisibility at actual convergent columns for RETURN.md.
 * Compile this single translation unit. Each line starts with a prime.
 * Positive indices are forced hits, negative indices are possible hits only.
 */
#define main window_weights_main
#include "window_weights.c"
#undef main

enum { LIMIT = 1 << 20 };
static int digits[LIMIT + 1];
static unsigned char composite[K];
static signed char hit[K];

int main(void)
{
    int n;
    if (!read_positive(&n, LIMIT)) return EXIT_FAILURE;
    for (int i = 1; i <= n; ++i)
        if (!read_positive(&digits[i], INT32_MAX)) return EXIT_FAILURE;
    for (int p = 2; p < K; p++) {
        if (composite[p]) continue;
        if (p <= (K-1)/p)
            for (int j = p*p; j < K; j += p) composite[j] = 1;
        if (p < 5) continue;
        const uint64_t recip = reciprocal_for(p);
        int two = (p-1) & (1-p);
        int a = 2;
        while (power(a, (p-1)/2, p) == 1) ++a;
        int gen = power(a, (p-1)/two, p);
        int x = gen;
        for (int j = 0; j < p; ++j) hit[j] = 0;
        for (int j = 1; j < two; ++j) {
            hit[x] = (256*j % two == 0) ? 1 : -1;
            x = reduce_product((uint64_t)x*gen, p, recip);
        }
        if (x != 1) return EXIT_FAILURE;
        /* Columns -1 and 0 represent 3 and the inverse of 2. */
        int old = 3, cur = (p+1)/2;
        printf("%d", p);
        for (int i = 1; i <= n; ++i) {
            int f = digits[i] == 1 ? cur : power(cur, digits[i], p);
            int next = reduce_product((uint64_t)old*f, p, recip);
            old = cur;
            cur = next;
            if (hit[cur]) printf(" %d", i*hit[cur]);
        }
        putchar('\n');
    }
    return fflush(stdout) == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
