/* First occurrence of every projective column modulo 4*3*5*7*11*13*17.
 * cc -std=c17 -O3 frame_scan.c -o frame_scan
 * ./frame_scan < digits.txt > first.bin
 * Native-endian uint32_t array, 0 means unseen. Input starts at a_1. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

enum { M = 4*3*5*7*11*13*17, L = 6*4*6*8*12*14*18 };
static uint32_t first[L];
static unsigned char labels[18][17][17];

static void init(void) {
    const unsigned mods[] = {4,3,5,7,11,13,17};
    for (unsigned j=0; j<sizeof mods / sizeof mods[0]; ++j) {
        unsigned p=mods[j];
        for (unsigned a=0; a<p; ++a)
            for (unsigned b=0; b<p; ++b) {
                if (p==4) {
                    labels[p][a][b]=(b%2) ? a*b%4 : 4+b/2;
                } else if (!b) {
                    labels[p][a][b]=p;
                } else {
                    unsigned t=0;
                    while (t*b%p!=a) ++t;
                    labels[p][a][b]=t;
                }
            }
    }
}

static inline unsigned label(unsigned x, unsigned y) {
    unsigned k=labels[4][x%4][y%4];
#define STEP(p) k=k*((p)+1)+labels[p][x%(p)][y%(p)]
    STEP(3);
    STEP(5);
    STEP(7);
    STEP(11);
    STEP(13);
    STEP(17);
#undef STEP
    return k;
}

int main(void) {
    init();
    unsigned x=1, y=0, u=0, v=1;
    uint32_t n=0;
    unsigned long long d;
    int status;
    while ((status=scanf("%llu",&d))==1) {
        if (d==0 || n==UINT32_MAX) return EXIT_FAILURE;
        d%=M;
        unsigned a=(x+d*u)%M, b=(y+d*v)%M;
        x=u; y=v; u=a; v=b;
        unsigned k=label(u,v);
        ++n;
        if (first[k]==0) first[k]=n;
    }
    if (!n || status!=EOF || ferror(stdin)) return EXIT_FAILURE;
    fprintf(stderr,"Read %lu positive digits\n",(unsigned long)n);
    if (fwrite(first,sizeof first[0],L,stdout)!=L || fflush(stdout) || ferror(stdout))
        return EXIT_FAILURE;
    return EXIT_SUCCESS;
}
