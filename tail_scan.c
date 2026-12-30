/* Exact copies of a_5, a_6, ... after a 1, including overlaps.
 * cc -O3 -std=c17 tail_scan.c -o tail_scan
 * ./tail_scan < digits.txt
 * Input starts at a_1. Abort rather than truncate a match longer than CAP. */
#include <stdio.h>
#include <ctype.h>
#include <limits.h>
#include <stdlib.h>

enum { CAP = 64, MAX_N = 100000000 };
static unsigned long prefix[CAP+1];
static unsigned count[CAP+1], first[CAP+1], last[CAP+1];

static void report(unsigned start, unsigned len, unsigned long actual)
{
    if (len < 6) return;
    printf("tail %u shift %u matched %u ", start, start-5, len);
    if (actual) printf("next %lu expected %lu\n", actual, prefix[len]);
    else puts("end of input");
}

/* Accept only space-separated, positive, representable digits. */
static int read_digit(unsigned long *out)
{
    int ch;
    do ch=getchar(); while (isspace(ch));
    if (ch==EOF) return 0;
    if (!isdigit(ch)) return -1;
    unsigned long x=0;
    do {
        unsigned d=(unsigned)(ch-'0');
        if (x>(ULONG_MAX-d)/10) return -1;
        x=10*x+d;
        ch=getchar();
    } while (isdigit(ch));
    if (ch!=EOF && !isspace(ch)) return -1;
    *out=x;
    return 1;
}

int main(void)
{
    unsigned n = 0, used = 0, starts[CAP+1];
    const unsigned long head[] = {1,1,1,2,2};
    unsigned long digit;
    int rc;
    while ((rc=read_digit(&digit))==1) {
        if (!digit || n==MAX_N || (n<5 && digit!=head[n])) return EXIT_FAILURE;
        ++n;
        if (n<5) continue;
        if (n-5<=CAP) prefix[n-5]=digit;
        unsigned next=0;
        for (unsigned h=0; h<used; ++h) {
            const unsigned j=starts[h], t=n-j;
            if (digit!=prefix[t]) {
                report(j, t, digit);
                continue;
            }
            if (t==CAP) {
                fputs("Match exceeds capacity. Increase CAP.\n",stderr);
                return EXIT_FAILURE;
            }
            ++count[t+1];
            if (!first[t+1]) first[t+1]=j;
            last[t+1]=j;
            starts[next++]=j;
        }
        /* Every 1 at or beyond index 5 starts a new candidate. */
        if (digit==1) starts[next++]=n+1;
        used=next;
    }
    if (rc!=0 || ferror(stdin) || n<6) return EXIT_FAILURE;
    for (unsigned h=0; h<used; ++h) report(starts[h], n+1-starts[h], 0);
    printf("digits %u\n",n);
    puts("length count first last");
    for (unsigned k=1; k<=CAP; ++k) {
        printf("%u %u %u %u\n", k, count[k], first[k], last[k]);
        if (!count[k]) break;
    }
    return fflush(stdout)!=0 || ferror(stdout);
}
