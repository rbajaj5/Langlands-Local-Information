/*
 * Screen the pinned log_3(2) digits for divisor_sieve.py.
 * cc -O3 -std=c17 -Wall -Wextra -pedantic divisor_scan.c -o divisor_scan
 * ./divisor_scan < digits.txt > screen.txt
 * Each output row contains i, v_(i-1), v_i (modulo 4 Q_23).
 */
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define Q17 255255U
#define MOD 446185740U

static uint64_t gcd64(uint64_t a, uint64_t b)
{
    while (b) {
        uint64_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static int keep(uint64_t x, uint64_t y, uint64_t next)
{
    /* The first row has different mod-4 and odd tests. The other
       three determinants already encode the mod-4 condition. */
    uint64_t d4 = gcd64((x+y) % 4, 4);
    if (d4 < 4 && next < 7)
        return 0;
    uint64_t h[] = {x, x+3*MOD-3*y, 3*x+5*MOD-5*y, 5*x+3*MOD-3*y};
    for (unsigned row = 0; row < 4; ++row) {
        if (next < 7) {
            if (h[row] % Q17 == 0)
                return 1;
        } else {
            uint64_t g = (4/d4)*(Q17/gcd64(h[row] % Q17, Q17));
            if (next + 2 > 2*g*g)
                return 1;
        }
    }
    return 0;
}

int main(void)
{
    uint64_t i=0, x=1, y=0, r=0, s=1;
    int ch = getchar();
    while (ch != EOF) {
        uint64_t a=0;
        if (ch < '1' || ch > '9')
            return EXIT_FAILURE;
        do {
            a=10*a+(unsigned)(ch-'0');
            if (a > UINT32_MAX)
                return EXIT_FAILURE;
            ch=getchar();
        } while (ch >= '0' && ch <= '9');
        if (ch!=' ' && ch!='\n' && ch!=EOF)
            return EXIT_FAILURE;
        if (i>=4 && keep(r,s,a))
            printf("%" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 "\n",
                   i,x,y,r,s);
        /* All products plus the previous component fit in uint64_t. */
        uint64_t u=(x+a*r)%MOD, v=(y+a*s)%MOD;
        x=r; y=s; r=u; s=v;
        ++i;
        if (ch != EOF)
            ch=getchar();
    }
    if (!i || ferror(stdin))
        return EXIT_FAILURE;
    printf("end %" PRIu64 "\n",i);
    return (fflush(stdout)==0 && !ferror(stdout)) ? EXIT_SUCCESS : EXIT_FAILURE;
}
