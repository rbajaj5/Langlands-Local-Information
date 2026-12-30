/* Certified simple continued fraction digits of ln 2 / ln 3. C17 + GMP.
 * cc -O3 -std=c17 certified_cf.c -lgmp -o certified_cf
 * ./certified_cf 65536 > digits.txt
 * Output: a_1 through a_N separated by spaces. The initial 0 is omitted.
 * Add -fopenmp to compute two independent logarithms concurrently.
 */
#include <errno.h>
#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>

enum { MAX_N = 100000000, LEAF = 128 };

/* Return D = product(2j+1), and
 * T = D * sum_{a <= j < b} q^(b-1-j)/(2j+1). */
static void split(mpz_t t, mpz_t d, unsigned long a, unsigned long b,
                  unsigned long q)
{
    if (b-a <= 12) {
        mpz_set_ui(t, 0);
        mpz_set_ui(d, 1);
        for (unsigned long j=a; j<b; ++j) {
            mpz_mul_ui(t,t,q*(2*j+1));
            mpz_add(t,t,d);
            mpz_mul_ui(d,d,2*j+1);
        }
        return;
    }
    unsigned long m = a + (b-a)/2;
    mpz_t u,v,w;
    mpz_inits(u,v,w,NULL);
    split(t,d,a,m,q);
    split(u,v,m,b,q);
    mpz_ui_pow_ui(w,q,b-m);
    mpz_mul(w,w,v);
    mpz_mul(t,t,w);
    mpz_addmul(t,d,u);
    mpz_mul(d,d,v);
    mpz_clears(u,v,w,NULL);
}

/* For m=5 or 7, return L with L < 2^bits * ln((m+1)/(m-1)) < L+2.
 * The omitted 2*atanh tail is below m^(-2n) <= 2^(-bits). */
static void logarithm(mpz_t l, unsigned long bits, unsigned long m)
{
    unsigned long q = m*m;
    unsigned long n = m == 5 ? (bits+3)/4 : (bits+4)/5;
    mpz_t d,w;
    mpz_inits(d,w,NULL);
    split(l,d,0,n,q);
    mpz_mul_2exp(l,l,bits+1);
    mpz_ui_pow_ui(w,q,n-1);
    mpz_mul_ui(w,w,m);
    mpz_mul(d,d,w);
    mpz_fdiv_q(l,l,d);
    mpz_clears(d,w,NULL);
}

typedef struct { mpz_t a,b,c,d; } Matrix;
static void init(Matrix *f)
{
    mpz_inits(f->a,f->b,f->c,f->d,NULL);
}
static void clear(Matrix *f)
{
    mpz_clears(f->a,f->b,f->c,f->d,NULL);
}

/* Each digit k gives [[k,1],[1,0]]. Apply the inverse of a word. */
static void undo(mpz_t u, mpz_t v, const Matrix *f, unsigned long n,
                 const mpz_t x, const mpz_t y)
{
    mpz_mul(u,f->d,x);
    mpz_submul(u,f->b,y);
    mpz_mul(v,f->a,y);
    mpz_submul(v,f->c,x);
    if (n%2) {
        mpz_neg(u,u);
        mpz_neg(v,v);
    }
}

static void product_entry(mpz_t dest, const mpz_t x, const mpz_t y,
                          const mpz_t u, const mpz_t v)
{
    mpz_mul(dest,x,u);
    mpz_addmul(dest,y,v);
}

/* The candidate generator may discard low bits. Correctness depends only
 * on solving the two exact endpoint inequalities after the entire run. */
static int extract(Matrix *f, unsigned long *digits, unsigned long n,
                   const mpz_t xx, const mpz_t yy, unsigned long rate)
{
    unsigned long bits = rate*n + 128;
    unsigned long length = mpz_sizeinbase(xx,2);
    unsigned long shift = length > bits ? length-bits : 0;
    mpz_t x,y,u,v;
    mpz_inits(x,y,u,v,NULL);
    mpz_tdiv_q_2exp(x,xx,shift);
    mpz_tdiv_q_2exp(y,yy,shift);
    int ok = mpz_cmp(x,y)>0 && mpz_sgn(y)>0;
    if (n<=LEAF) {
        mpz_set_ui(f->a,1);
        mpz_set_ui(f->d,1);
        for (unsigned long j=0; j<n && ok; ++j) {
            if (!mpz_sgn(y)) { ok=0; break; }
            mpz_tdiv_qr(u,v,x,y);
            if (!mpz_fits_ulong_p(u)) { ok=0; break; }
            digits[j]=mpz_get_ui(u);
            mpz_addmul_ui(f->b,f->a,digits[j]);
            mpz_addmul_ui(f->d,f->c,digits[j]);
            mpz_swap(f->a,f->b);
            mpz_swap(f->c,f->d);
            mpz_swap(x,y);
            mpz_swap(y,v);
        }
    } else if (ok) {
        unsigned long k=n/2;
        Matrix g,h;
        init(&g);
        init(&h);
        ok = extract(&g,digits,k,x,y,rate);
        if (ok) {
            undo(u,v,&g,k,x,y);
            ok = extract(&h,digits+k,n-k,u,v,rate);
        }
        if (ok) {
            product_entry(f->a,g.a,g.b,h.a,h.c);
            product_entry(f->b,g.a,g.b,h.b,h.d);
            product_entry(f->c,g.c,g.d,h.a,h.c);
            product_entry(f->d,g.c,g.d,h.b,h.d);
        }
        clear(&h);
        clear(&g);
    }
    mpz_clears(x,y,u,v,NULL);
    return ok;
}

static int inside(const Matrix *f, unsigned long n, const mpz_t x, const mpz_t y)
{
    mpz_t u,v;
    mpz_inits(u,v,NULL);
    undo(u,v,f,n,x,y);
    int ok=mpz_cmp(u,v)>0 && mpz_sgn(v)>0;
    mpz_clears(u,v,NULL);
    return ok;
}

int main(int argc, char **argv)
{
    if (argc!=2 || argv[1][0]<'1' || argv[1][0]>'9') {
        fputs("Usage: certified_cf N\n",stderr);
        return 1;
    }
    errno=0;
    char *end;
    unsigned long n=strtoul(argv[1],&end,10);
    if (*end || errno || !n || n>MAX_N || sizeof(unsigned long)<8) {
        fputs("Require 64-bit unsigned long and 1 <= N <= 100000000\n",stderr);
        return 1;
    }
    unsigned long *digits=malloc(n*sizeof(*digits));
    if (!digits) return 1;
    unsigned long bits=4*n+256;
    mpz_t l,m,x,y;
    mpz_inits(l,m,x,y,NULL);
#ifdef _OPENMP
#pragma omp parallel sections num_threads(2)
#endif
    {
#ifdef _OPENMP
#pragma omp section
#endif
        { logarithm(l,bits,5); }
#ifdef _OPENMP
#pragma omp section
#endif
        { logarithm(m,bits,7); }
    }
    /* l/2^bits approximates ln(3/2), m/2^bits approximates ln(4/3).
     * x,y approximate 2^bits times ln3,ln2 respectively. */
    mpz_add(y,l,m);
    mpz_add(x,y,l);
    int ok=0;
    for (unsigned long rate=5; rate<=8 && !ok; rate+=3) {
        Matrix f;
        init(&f);
        if (extract(&f,digits,n,x,y,rate)) {
            mpz_add_ui(y,y,4);
            ok=inside(&f,n,x,y);
            mpz_sub_ui(y,y,4);
            mpz_add_ui(x,x,6);
            ok=ok && inside(&f,n,x,y);
            mpz_sub_ui(x,x,6);
            if (ok) fprintf(stderr,"Certified %lu digits, last denominator %zu bits\n",
                            n,mpz_sizeinbase(f.a,2));
        }
        clear(&f);
    }
    mpz_clears(l,m,x,y,NULL);
    if (!ok) {
        fputs("Failed to certify the requested length. No digits written.\n",stderr);
        free(digits);
        return 1;
    }
    for (unsigned long j=0; j<n; ++j)
        printf("%lu%c",digits[j],j+1==n?'\n':' ');
    free(digits);
    return fflush(stdout)==0 && !ferror(stdout) ? 0 : 1;
}
