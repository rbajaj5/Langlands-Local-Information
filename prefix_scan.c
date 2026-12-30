/* Count occurrences of the altered left contexts from PREFIX.md.
 * cc -O3 -std=c17 prefix_scan.c -o prefix_scan
 * ./prefix_scan <digits.txt
 * The first input digit is a_1. The reported position refers to the
 * first digit of the copied tail, excluding the preceding context. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <inttypes.h>

enum { CAP = 100000000 };
static uint32_t *a;

static int scan(uint32_t n, int row, uint32_t M)
{
    /* M=0 requests exact equality. The first, varying row is modular only. */
    uint32_t context[4] = {2, 2, 1, 2};
    if (row == 0) {
        uint32_t Q = M/4;
        context[0] = Q*(3*(Q%4)%4)-1;
    }
    if (row == 2) context[1] = 3;
    if (row == 3) context[0] = 1;
    uint32_t width = row == 3 ? 1 : 4;
    uint32_t best = 0, where = 0, count = 0, copies = 0;
    uint32_t small[7] = {0};
    for (uint32_t j=5+width; j<=n; ++j) {
        /* Check the most selective coordinates first. */
        if ((M ? a[j]%M : a[j]) != 2) continue;
        uint32_t h = 0;
        for (; h<width; ++h) {
            uint32_t x = a[j-width+h];
            if ((M ? x%M : x) != context[h]) break;
        }
        if (h != width) continue;
        uint32_t t = 1;
        for (; j+t<=n; ++t) {
            uint32_t x = a[j+t], y = a[5+t];
            if (M ? x%M != y%M : x != y) break;
        }
        ++copies;
        for (uint32_t k=1; k<=6 && k<=t; ++k) ++small[k];
        if (t > best) { best=t; where=j; count=1; }
        else if (t == best) ++count;
    }
    printf("M=%"PRIu32" row=%d lengths 1..6", M, row);
    for (unsigned k=1; k<=6; ++k) printf(" %"PRIu32, small[k]);
    printf(" max=%"PRIu32" first=%"PRIu32" ties=%"PRIu32"\n",best,where,count);
    return copies==small[1];
}

int main(void)
{
    a = malloc((CAP+1U)*sizeof *a);
    if (!a) return EXIT_FAILURE;
    uint32_t n=0;
    unsigned long long d;
    int rc;
    while ((rc=scanf("%llu",&d))==1) {
        if (!d || d>UINT32_MAX || n==CAP) { free(a); return EXIT_FAILURE; }
        a[++n]=(uint32_t)d;
    }
    if (rc!=EOF || ferror(stdin) || n<6 ||
        a[1]!=1 || a[2]!=1 || a[3]!=1 || a[4]!=2 || a[5]!=2) {
        free(a);
        return EXIT_FAILURE;
    }
    printf("length %"PRIu32"\n", n);
    uint32_t levels[] = {0, 12, 60, 420, 1021020, 19399380, 446185740};
    for (unsigned l=0; l<sizeof levels/sizeof levels[0]; ++l)
        for (int r=levels[l] ? 0 : 1; r<4; ++r)
            if (!scan(n,r,levels[l])) { free(a); return EXIT_FAILURE; }
    free(a);
    return fflush(stdout)!=0 || ferror(stdout);
}
