/* Four fixed continued fractions. Usage: ./cusp_scan <digits.txt
 * Input from certified_cf.c, omitting a_0. No original columns needed.
 * See CUSPS.md for the residual matrix invariant and stopping test. */
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>

typedef long long Z;
#ifndef ODD_PRODUCT
#define ODD_PRODUCT 4849845
#endif
enum { Q = ODD_PRODUCT, M = 4*Q };
_Static_assert(Q >= 3 && Q%2 && Q <= INT_MAX/4, "Need odd Q in range");

static void require(int ok)
{
    if (!ok) {
        fputs("Input, arithmetic bound or certificate failed\n", stderr);
        exit(1);
    }
}

/* Bound all single entries and input digits by H=3e9. A product plus
 * one entry fits in signed 64 bits since H^2+H < 2^63. During export,
 * digit<=a/c<=H and digit*(c+d)<=a+b. Thus (digit+1)*(c+d)<=4H,
 * including the comparison before export. Also q,s<M<=INT_MAX. */
static int small(Z x) { return -3000000000LL <= x && x <= 3000000000LL; }

int main(void)
{
    const char *ray[] = {"(3,1)", "(5,3)", "(3,5)"};
    /* Previous and current denominators at original i=3. */
    Z old[] = {5,7,0}, cur[] = {7,9,1};
    Z a=-1,b=3,c=0,d=4;       /* Residual matrix for (3 - 1/theta)/4 */
    Z s=1,q=0,i=0,j=-1,pending=0,x;
    int rc;
    printf("Q %d\n", Q);
    while ((rc=scanf("%lld",&x))==1) {
        require(x>=1 && small(x) && i<100000000);
        ++i;
        if (i<=4) require(x==(i==4 ? 2 : 1));
        if (i>=4) {
            for (int k=0;k<3;++k) {
                Z digit = k==2 && i==4 ? 1 : x;
                Z next=(digit*cur[k]+old[k])%M;
                old[k]=cur[k]; cur[k]=next;
                if (!next)
                    printf("%lld %s j=%lld prev=%lld q=0\n",
                           i,ray[k],i-(k==2 ? 3 : 0),old[k]);
            }
        }
        /* Read one input digit and export every forced output digit. */
        Z top=a*x+b, bot=c*x+d;
        b=a; a=top; d=c; c=bot;
        for (;;) {
            require(small(a) && small(b) && small(c) && small(d));
            require(c>=0 && c+d>=0 && a>=0 && a+b>=0);
            if (!c || !(c+d)) break;
            Z lo=a/c, other=(a+b)/(c+d);
            Z digit=lo<other ? lo : other;
            if (a>(digit+1)*c || a+b>(digit+1)*(c+d)) break;
            Z next=(digit*q+s)%M;
            int pass=q%Q==0 && q%2 && digit>=4+(q*next)%4;
            require(pass==(pending!=0));
            if (pass) {
                printf("%lld (0,1) j=%lld prev=%lld q=%lld next=%lld threshold=%lld digit=%lld\n",
                       pending,j,s,q,next,4+q*next%4,digit);
                pending=0;
            }
            s=q; q=next; ++j;
            Z rem=a-digit*c, rem2=b-digit*d;
            a=c; b=d; c=rem; d=rem2;
        }
        if (a==4 && 0<=b && b<4 && !c && d==1 && q%Q==0 && q%2) {
            require(!pending && (s+b*q)%4==0);
            pending=i;
        }
    }
    require(rc==EOF && !ferror(stdin) && i>=4 && !pending);
    printf("input digits %lld, first slope digits including zero %lld\n",i,j+1);
    return fflush(stdout)!=0 || ferror(stdout);
}
