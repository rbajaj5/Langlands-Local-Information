/* Stream digits of (c-y)/M from a certified prefix of theta.
 * cc -O3 -std=c17 -Wall -Wextra ray_stream.c -o ray_stream
 * ./ray_stream 17 < digits.txt > events.txt
 * All four rows, integer arithmetic. See COVER.md for endpoint conventions. */
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef uint64_t U;
typedef struct {
    U a, b, c, d;       /* endpoints a/c, b/d */
    U x, y, r, n;       /* previous and current auxiliary column mod M */
    U out;              /* includes the initial zero */
} State;

static U M;

static U madd(U s, U k, U x)
{
    if (x && k > (UINT64_MAX-s)/x) {
        fputs("Endpoint overflow\n", stderr);
        exit(EXIT_FAILURE);
    }
    return s+k*x;
}

static void consume(State *f, U digit)
{
    /* Endpoints at infinity and 1 move to digit and digit+1. */
    U a=madd(f->b, digit-1, f->a), c=madd(f->d, digit-1, f->c);
    f->b=madd(a, 1, f->a);
    f->d=madd(c, 1, f->c);
    f->a=a; f->c=c;
}

static void emit(State *f, unsigned row)
{
    while (f->c && f->d) {
        U k=f->a/f->c;
        if (k!=f->b/f->d) break;
        if ((f->out==0) != (k==0)) exit(EXIT_FAILURE);
        if (f->out>=3 && k>=M)
            printf("%u %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64
                   " %" PRIu64 " %" PRIu64 "\n",row,f->out-1,k,f->x,f->y,f->r,f->n);
        U a=f->a-k*f->c, b=f->b-k*f->d;
        f->a=f->c; f->b=f->d; f->c=a; f->d=b;
        U r=(f->x+(k%M)*f->r)%M, n=(f->y+(k%M)*f->n)%M;
        f->x=f->r; f->y=f->n; f->r=r; f->n=n;
        ++f->out;
    }
}

int main(int argc, char **argv)
{
    if (argc!=2) return EXIT_FAILURE;
    if (!strcmp(argv[1],"17")) M=1021020;
    else if (!strcmp(argv[1],"19")) M=19399380;
    else if (!strcmp(argv[1],"13")) M=60060;
    else if (!strcmp(argv[1],"5")) M=60;
    else return EXIT_FAILURE;
    const U prefix[]={1,1,1,2};
    const U cols[][4]={{2,3,5,8},{2,3,5,8},{3,4,8,11},{2,1,5,2}};
    State rows[4];
    for (unsigned j=0;j<4;++j) {
        const U *v=cols[j];
        U Q=M/4, shift=j ? 3 : Q*((3*Q)%4);
        U a=shift*v[3]-v[2], c=M*v[3];
        rows[j]=(State){a,a+shift*v[1]-v[0],c,c+M*v[1],0,1,1,0,0};
    }
    U count=0;
    int ch=getchar();
    while (ch!=EOF) {
        if (ch<'1'||ch>'9') return EXIT_FAILURE;
        U k=0;
        do {
            k=madd((unsigned)(ch-'0'),10,k);
            ch=getchar();
        } while (ch>='0' && ch<='9');
        if (ch!=' ' && ch!='\n' && ch!=EOF) return EXIT_FAILURE;
        if (count<4 && k!=prefix[count]) return EXIT_FAILURE;
        ++count;
        if (count>=4) for (unsigned j=0;j<4;++j) {
            if (count>4) consume(&rows[j],k);
            emit(&rows[j],j);
        }
        if (ch!=EOF) ch=getchar();
    }
    if (count<4 || ferror(stdin)) return EXIT_FAILURE;
    printf("end %" PRIu64,count);
    for (unsigned j=0;j<4;++j) printf(" %" PRIu64,rows[j].out);
    putchar('\n');
    return fflush(stdout)==0 && !ferror(stdout) ? EXIT_SUCCESS : EXIT_FAILURE;
}
