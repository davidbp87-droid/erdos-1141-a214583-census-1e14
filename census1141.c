/* Erdős #1141 census: n <= X such that n-k^2 is prime for every k>=1
 * with k^2<n and gcd(k,n)=1 (OEIS A214583).  X=10^14 in the published run.
 *
 * Method.  Direct check for n<=N0.  For n>N0, n>3 a term is even (k=1),
 * write n=2m.  Sieve lemma: for an odd prime p<=127, if n mod p is a
 * nonzero quadratic residue r^2, some prime s<=B with s=+/-r (mod p) is
 * coprime to n (otherwise the product of all such s, >X>=n by products.py,
 * would divide n); then p | n-s^2 and n-s^2>p, so n fails.  Hence a term
 * n>N0=B^2+127 has n mod p in {0} u QNR(p) for every odd prime p<=127.
 * We enumerate m by a wheel modulo M=3*5*...*29 (allowed classes only),
 * then apply the remaining primes 31..127 as periodic bit masks over the
 * quotient t=(m-a)/M, and check every survivor directly from the
 * definition (deterministic Miller-Rabin, bases 2..23, valid <3.825e18).
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

static uint64_t Xglob;
static const uint64_t Bglob = 3853;            /* from products.py, X=1e14 */
static uint64_t N0glob;                        /* B^2+127 */

static uint64_t ugcd(uint64_t a, uint64_t b){ while(b){ uint64_t t=a%b; a=b; b=t; } return a; }
static uint64_t mulmod(uint64_t a, uint64_t b, uint64_t mod){
    return (uint64_t)((unsigned __int128)a*b % mod);
}
static uint64_t powmod(uint64_t a, uint64_t e, uint64_t mod){
    uint64_t r=1%mod;
    while(e){ if(e&1) r=mulmod(r,a,mod); a=mulmod(a,a,mod); e>>=1; }
    return r;
}
static int is_prime_mr(uint64_t n){
    if(n<2) return 0;
    static const uint64_t small[]={2,3,5,7,11,13,17,19,23,29,31,37};
    for(int i=0;i<12;i++){
        if(n==small[i]) return 1;
        if(n%small[i]==0) return 0;
    }
    uint64_t d=n-1; int s=0;
    while((d&1)==0){ d>>=1; s++; }
    /* bases 2..23: deterministic for n < 3,825,123,056,546,413,051 */
    static const uint64_t bases[]={2,3,5,7,11,13,17,19,23};
    for(int i=0;i<9;i++){
        uint64_t a=bases[i]%n;
        if(a==0) continue;
        uint64_t x=powmod(a,d,n);
        if(x==1||x==n-1) continue;
        int comp=1;
        for(int r=1;r<s;r++){ x=mulmod(x,x,n); if(x==n-1){ comp=0; break; } }
        if(comp) return 0;
    }
    return 1;
}
/* first failing k for even n, or 0 if n is a term */
static uint64_t first_witness(uint64_t n){
    for(uint64_t k=1;k*k<n;k+=2){
        if(ugcd(k,n)!=1) continue;
        if(!is_prime_mr(n-k*k)) return k;
    }
    return 0;
}

typedef struct { uint64_t n; uint64_t w; } Surv;
static Surv *surv=NULL; static size_t nsurv=0, capsurv=0;
static void push_surv(uint64_t n, uint64_t w){
    if(nsurv==capsurv){ capsurv=capsurv?capsurv*2:1024; surv=realloc(surv,capsurv*sizeof(Surv)); if(!surv){perror("realloc");exit(1);} }
    surv[nsurv].n=n; surv[nsurv].w=w; nsurv++;
}
static int cmp_surv(const void *a,const void *b){
    uint64_t x=((const Surv*)a)->n, y=((const Surv*)b)->n;
    return (x>y)-(x<y);
}

int main(int argc,char**argv){
    if(argc<4){ fprintf(stderr,"usage: %s X survivors.txt terms.txt\n",argv[0]); return 2; }
    Xglob=strtoull(argv[1],NULL,10);
    N0glob=Bglob*Bglob+127;
    if(Xglob>100000000000000ULL){ fprintf(stderr,"X>1e14: B not certified\n"); return 2; }
    struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);

    /* odd primes <=127 by sieve */
    int iscomp[128]={0}; int primes[64]; int npr=0;
    for(int i=2;i<=127;i++) if(!iscomp[i]){ if(i>2) primes[npr++]=i; for(int j=i*i;j<=127;j+=i) iscomp[j]=1; }

    /* ---- direct census n<=N0 (prime table) ---- */
    uint64_t *terms=NULL; size_t nterms=0,capterms=0;
    {
        uint8_t *isp=malloc(N0glob+1); memset(isp,1,N0glob+1);
        isp[0]=isp[1]=0;
        for(uint64_t i=2;i*i<=N0glob;i++) if(isp[i]) for(uint64_t j=i*i;j<=N0glob;j+=i) isp[j]=0;
        for(uint64_t n=2;n<=N0glob && n<=Xglob;n++){
            int ok=1;
            for(uint64_t k=1;k*k<n;k++){
                if(ugcd(k,n)!=1) continue;
                if(!isp[n-k*k]){ ok=0; break; }
            }
            if(ok){
                if(nterms==capterms){ capterms=capterms?capterms*2:64; terms=realloc(terms,capterms*8); }
                terms[nterms++]=n;
            }
        }
        free(isp);
    }
    printf("direct n<=%llu: %zu terms\n",(unsigned long long)N0glob,nterms);

    /* ---- wheel classes modulo M=product of odd primes 3..29 ---- */
    const int NWHEEL=9;
    uint64_t M=1; for(int i=0;i<NWHEEL;i++) M*= (uint64_t)primes[i];
    uint64_t *classes=malloc(sizeof(uint64_t)); classes[0]=0; size_t ncl=1; uint64_t mod=1;
    for(int i=0;i<NWHEEL;i++){
        int p=primes[i];
        int allowed[128]; int na=0;
        for(int c=0;c<p;c++){
            int v=(2*c)%p;
            if(v==0 || powmod(v,(p-1)/2,p)==(uint64_t)(p-1)) allowed[na++]=c;
        }
        /* inverse of mod modulo p */
        uint64_t inv=1; while((mod%p)*inv%p!=1) inv++;
        uint64_t *next=malloc(ncl*na*sizeof(uint64_t)); size_t nn=0;
        for(size_t j=0;j<ncl;j++){
            uint64_t a=classes[j];
            for(int t=0;t<na;t++){
                int64_t diff=(int64_t)allowed[t]-(int64_t)(a%p);
                int64_t tt=((diff*(int64_t)inv)%p+p)%p;
                next[nn++]=a+mod*(uint64_t)tt;
            }
        }
        free(classes); classes=next; ncl=nn; mod*= (uint64_t)p;
    }
    if(mod!=M){ fprintf(stderr,"wheel modulus mismatch\n"); return 1; }
    printf("wheel M=%llu classes=%zu\n",(unsigned long long)M,ncl);

    /* ---- mask tables for remaining primes ---- */
    typedef struct { int p; uint64_t *mask; uint64_t invM; int step; } MaskTab;
    MaskTab tabs[64]; int ntabs=0;
    for(int i=NWHEEL;i<npr;i++){
        int p=primes[i];
        MaskTab *T=&tabs[ntabs++];
        T->p=p; T->step=64%p;
        T->mask=malloc(p*sizeof(uint64_t));
        uint8_t *A0=malloc(p);
        for(int j=0;j<p;j++){
            uint64_t v=(2*(M%p)*(uint64_t)j)%p;
            A0[j]=(v==0 || powmod(v,(p-1)/2,p)==(uint64_t)(p-1));
        }
        for(int off=0;off<p;off++){
            uint64_t w=0;
            for(int b=0;b<64;b++) if(A0[(off+b)%p]) w|=1ULL<<b;
            T->mask[off]=w;
        }
        free(A0);
        uint64_t inv=1; while((M%p)*inv%p!=1) inv++;
        T->invM=inv;
    }

    /* ---- sieve each wheel class ---- */
    uint64_t mmax=Xglob/2, mmin=N0glob/2+1;   /* n=2m, N0<n<=X */
    size_t maxwords=0;
    for(size_t ci=0;ci<ncl;ci++){
        uint64_t a=classes[ci];
        if(a>mmax && a>M) { /* still may have t=0 only if a<=mmax */ }
        uint64_t tmin = (a>=mmin)?0:((mmin-a+M-1)/M);
        if(a>mmax) continue;
        uint64_t tmax=(mmax-a)/M;
        if(tmax<tmin) continue;
        uint64_t L=tmax-tmin+1;
        size_t W=(size_t)((L+63)/64);
        if(W>maxwords) maxwords=W;
    }
    uint64_t *bits=malloc(maxwords*sizeof(uint64_t));
    for(size_t ci=0;ci<ncl;ci++){
        uint64_t a=classes[ci];
        if(a>mmax) continue;
        uint64_t tmin = (a>=mmin)?0:((mmin-a+M-1)/M);
        uint64_t tmax=(mmax-a)/M;
        if(tmax<tmin) continue;
        uint64_t L=tmax-tmin+1;
        size_t W=(size_t)((L+63)/64);
        for(size_t w=0;w<W;w++) bits[w]=~0ULL;
        if(L%64) bits[W-1]=(1ULL<<(L%64))-1;
        for(int ti=0;ti<ntabs;ti++){
            MaskTab *T=&tabs[ti]; int p=T->p;
            int off=(int)((tmin + T->invM*(a%p))%p);
            for(size_t w=0;w<W;w++){
                bits[w]&=T->mask[off];
                off+=T->step; if(off>=p) off-=p;
            }
        }
        for(size_t w=0;w<W;w++){
            uint64_t word=bits[w];
            while(word){
                int b=__builtin_ctzll(word); word&=word-1;
                uint64_t t=tmin+64*w+b;
                uint64_t n=2*(a+M*t);
                uint64_t wit=first_witness(n);
                push_surv(n,wit);
                if(wit==0){
                    if(nterms==capterms){ capterms=capterms?capterms*2:64; terms=realloc(terms,capterms*8); }
                    terms[nterms++]=n;
                }
            }
        }
    }
    free(bits); free(classes);
    qsort(surv,nsurv,sizeof(Surv),cmp_surv);
    /* terms: direct part sorted, survivor terms appended unsorted; sort all */
    for(size_t i=1;i<nterms;i++){ uint64_t v=terms[i]; size_t j=i; while(j>0&&terms[j-1]>v){terms[j]=terms[j-1];j--;} terms[j]=v; }

    FILE *fs=fopen(argv[2],"w"); if(!fs){perror("survivors");return 1;}
    uint64_t fnv=1469598103934665603ULL; uint64_t maxw=0;
    static const uint64_t chk[]={10000000000ULL,100000000000ULL,1000000000000ULL,10000000000000ULL,100000000000000ULL};
    size_t chkcount[5]={0,0,0,0,0};
    for(size_t i=0;i<nsurv;i++){
        fprintf(fs,"%llu %llu\n",(unsigned long long)surv[i].n,(unsigned long long)surv[i].w);
        if(surv[i].w>maxw) maxw=surv[i].w;
        for(int c=0;c<5;c++) if(surv[i].n<=chk[c]) chkcount[c]++;
        uint64_t h=surv[i].n*1000003ULL+surv[i].w;
        for(int b=0;b<8;b++){ fnv^=(h>>(8*b))&0xff; fnv*=1099511628211ULL; }
    }
    fclose(fs);
    FILE *ft=fopen(argv[3],"w"); if(!ft){perror("terms");return 1;}
    for(size_t i=0;i<nterms;i++) fprintf(ft,"%llu\n",(unsigned long long)terms[i]);
    fclose(ft);

    clock_gettime(CLOCK_MONOTONIC,&t1);
    double el=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
    printf("X=%llu survivors=%zu max_witness_k=%llu fnv1a64=%016llx\n",
        (unsigned long long)Xglob,nsurv,(unsigned long long)maxw,(unsigned long long)fnv);
    for(int c=0;c<5;c++) if(chk[c]<=Xglob) printf("survivors<=%llu: %zu\n",(unsigned long long)chk[c],chkcount[c]);
    printf("terms=%zu largest=%llu\n",nterms,nterms?(unsigned long long)terms[nterms-1]:0);
    printf("elapsed_s=%.3f\n",el);
    return 0;
}
