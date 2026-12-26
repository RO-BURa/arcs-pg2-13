/* Projection (Radon) search for a t-fold blocking set of size N in PG(2,Q), Q prime (compile with -DQ=13).
   usage: search allowed.txt m t N ext1 ext2 ...   (externals = directions outside B: slopes 0..Q-1, or Q for vertical)
   Directions: slope s (lines y = s x + c, intercept c = y - s x), and Q = vertical (x = c).
   B-direction patterns: allowed tuples with entry[Q] == m-t, all entries <= m-t, first Q entries indexed by intercept.
   External patterns: all vectors of length Q, entries <= m-t, summing to LO-(m-t).
   Condition: at each affine point the Q+1 excesses add to LO or HI = LO+Q, LO = N-(Q+1)t.
   Generalised from the PG(2,11) program; direction order, normalisation and span test as there. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifndef Q
#define Q 13
#endif
#define ND (Q+1)
#define NP (Q*Q)
typedef struct { int n; unsigned char (*p)[Q]; } Dom;
static int m,E,T,NB,LO,HI; static int isext[ND];
static int ci_[ND][NP];
static Dom dom[ND];
static int order[ND];
static unsigned char basis[ND+1][NP][NP]; static int brk[ND+1]; static int bpiv[ND+1][NP];
static int annr[ND+1]; static unsigned char ann[ND+1][NP][NP]; static unsigned char *pkey[ND]; static int KL_; static unsigned char *KEYBASE;
static long nodes[ND+1]; static long nsol=0; static int PART=0,NPART=1; static long bidx=0;
static unsigned char (*allp)[ND]; static int nall=0;
static void addpat(Dom*d,const unsigned char*v){ d->p=realloc(d->p,(d->n+1)*Q); memcpy(d->p[d->n],v,Q); d->n++; }
static int haspat(Dom*d,const unsigned char*v){ for(int i=0;i<d->n;i++) if(!memcmp(d->p[i],v,Q)) return 1; return 0; }
static void comps(Dom*d,unsigned char*v,int k,int rem){ if(k==Q){ if(rem==0) addpat(d,v); return;} for(int x=0;x<=rem&&x<=E;x++){v[k]=x; comps(d,v,k+1,rem-x);} }
/* reduce vector r (mod Q) against echelon basis level L; return 1 if reduces to zero */
static int inspan(int L,const int*r){ int v[NP]; for(int i=0;i<NP;i++) v[i]=((r[i]%Q)+Q)%Q;
  for(int b=0;b<brk[L];b++){ int c=bpiv[L][b]; if(v[c]){ int f=v[c]; for(int i=0;i<NP;i++) v[i]=(v[i]-f*basis[L][b][i]%Q+Q*Q)%Q; } }
  for(int i=0;i<NP;i++) if(v[i]) return 0; return 1; }
static void buildspan(int L){ /* span of indicator vectors of all lines in directions order[L..11] */
  brk[L]=0;
  for(int t=L;t<ND;t++){ int D=order[t]; for(int c=0;c<Q;c++){ int v[NP]; for(int i=0;i<NP;i++) v[i]=(ci_[D][i]==c);
      for(int b=0;b<brk[L];b++){ int pc=bpiv[L][b]; if(v[pc]){ int f=v[pc]; for(int i=0;i<NP;i++) v[i]=(v[i]-f*basis[L][b][i]%Q+Q*Q)%Q; } }
      int pc=-1; for(int i=0;i<NP;i++) if(v[i]){pc=i;break;}
      if(pc<0) continue; int inv=1; for(int k=0;k<Q-2;k++) inv=inv*v[pc]%Q;
      for(int i=0;i<NP;i++) v[i]=v[i]*inv%Q;
      /* eliminate pc from existing rows to keep reduced form */
      for(int b=0;b<brk[L];b++){ int f=basis[L][b][pc]; if(f) for(int i=0;i<NP;i++) basis[L][b][i]=(basis[L][b][i]-f*v[i]%Q+Q*Q)%Q; }
      for(int i=0;i<NP;i++) basis[L][brk[L]][i]=v[i]; bpiv[L][brk[L]]=pc; brk[L]++; } }
}
static void buildann(int L){ annr[L]=0; int isp[NP]={0}; for(int b=0;b<brk[L];b++) isp[bpiv[L][b]]=1;
  for(int f=0;f<NP;f++){ if(isp[f]) continue; for(int i=0;i<NP;i++) ann[L][annr[L]][i]=0; ann[L][annr[L]][f]=1;
    for(int b=0;b<brk[L];b++) ann[L][annr[L]][bpiv[L][b]]=(Q-basis[L][b][f])%Q; annr[L]++; } }
static void key_of(int L,const int*v,unsigned char*out){ for(int r=0;r<annr[L];r++){ long s=0; for(int i=0;i<NP;i++) s+=ann[L][r][i]*(long)(((v[i]%Q)+Q)%Q); out[r]=s%Q; } }
static int keycmp(const void*a,const void*b){ return memcmp(KEYBASE+(long)(*(const int*)a)*NP,KEYBASE+(long)(*(const int*)b)*NP,KL_); }
static int *sidx[ND];
static void rec(int d,int*part){
  nodes[d]++;
  if(d==ND){ for(int i=0;i<NP;i++) if(part[i]!=LO&&part[i]!=HI) return; nsol++;
    printf("SOLUTION:"); for(int i=0;i<NP;i++) if(part[i]==HI) printf(" %d",i); printf("\n"); return; }
  int D=order[d]; Dom*dd=&dom[d];
  int np_[NP], r[NP];
  unsigned char want[NP]; int kl=(d+1<ND)?annr[d+1]:0;
  if(d+1<ND){ for(int i=0;i<NP;i++) r[i]=LO-part[i]; key_of(d+1,r,want); }
  int lo_=0,hi_=dd->n;
  if(d+1<ND){ /* binary search range of keys equal to want */
    int a=0,b=dd->n; while(a<b){ int mid=(a+b)/2; if(memcmp(pkey[d]+(long)sidx[d][mid]*NP,want,kl)<0) a=mid+1; else b=mid; } lo_=a;
    b=dd->n; while(a<b){ int mid=(a+b)/2; if(memcmp(pkey[d]+(long)sidx[d][mid]*NP,want,kl)<=0) a=mid+1; else b=mid; } hi_=a; }
  for(int jj=lo_;jj<hi_;jj++){ int j=(d+1<ND)?sidx[d][jj]:jj;
    int ok=1; for(int i=0;i<NP;i++){ np_[i]=part[i]+dd->p[j][ci_[D][i]]; if(np_[i]>HI){ok=0;break;} }
    if(!ok) continue;
    if(d==1){ long id=bidx++; if(id%NPART!=PART) continue; }
    for(int i=0;i<NP;i++) r[i]=LO-np_[i];
    if(d+1<ND){ /* membership already enforced by the annihilator key */ }
    else { int z=1; for(int i=0;i<NP;i++) if(((r[i]%Q)+Q)%Q){z=0;break;} if(!z) continue; }
    rec(d+1,np_);
  }
}
int main(int argc,char**argv){
  if(getenv("NPART")){NPART=atoi(getenv("NPART"));PART=atoi(getenv("PART"));}
  FILE*f=fopen(argv[1],"r"); m=atoi(argv[2]); T=atoi(argv[3]); NB=atoi(argv[4]); E=m-T; LO=NB-ND*T; HI=LO+Q;
  for(int a=5;a<argc;a++) isext[atoi(argv[a])]=1;
  allp=malloc((long)2000000*ND);
  { int t[ND]; for(;;){ int ok=1; for(int i=0;i<ND;i++) if(fscanf(f,"%d",&t[i])!=1){ok=0;break;} if(!ok) break; for(int i=0;i<ND;i++) allp[nall][i]=t[i]; nall++; } }
  for(int D=0;D<ND;D++) for(int x=0;x<Q;x++) for(int y=0;y<Q;y++){ int i=x*Q+y; ci_[D][i]= D==Q? x : ((y-D*x)%Q+Q)%Q; }
  /* order: D1,D2 = last two B directions (descending slope), then externals, then other B directions */
  int nb=0,bd[ND],ne=0,ed[ND]; for(int D=Q;D>=0;D--){ if(isext[D]) ed[ne++]=D; else bd[nb++]=D; }
  int k=0; order[k++]=bd[0]; order[k++]=bd[1]; for(int i=0;i<ne;i++) order[k++]=ed[i]; for(int i=2;i<nb;i++) order[k++]=bd[i];
  for(int L=0;L<ND;L++){ int D=order[L]; dom[L].n=0; dom[L].p=NULL;
    if(isext[D]){ unsigned char v[Q]; comps(&dom[L],v,0,LO-E); }
    else for(int a=0;a<nall;a++){ if(allp[a][Q]!=E) continue; int mx=0; for(int i=0;i<Q;i++) if(allp[a][i]>mx) mx=allp[a][i]; if(mx>E) continue;
        unsigned char v[Q]; for(int i=0;i<Q;i++) v[i]=allp[a][i];
        if(L==0){ /* canonical = lexicographically largest image under c -> lam c + b */
          unsigned char best[Q]; int first=1;
          for(int lam=1;lam<Q;lam++) for(int b=0;b<Q;b++){ unsigned char w[Q]; for(int c=0;c<Q;c++) w[(lam*c+b)%Q]=v[c]; if(first||memcmp(w,best,Q)>0){memcpy(best,w,Q);first=0;} }
          memcpy(v,best,Q);
        } else if(L==1){ unsigned char best[Q]; int first=1;
          for(int b=0;b<Q;b++){ unsigned char w[Q]; for(int c=0;c<Q;c++) w[(c+b)%Q]=v[c]; if(first||memcmp(w,best,Q)>0){memcpy(best,w,Q);first=0;} }
          memcpy(v,best,Q); }
        if(!haspat(&dom[L],v)) addpat(&dom[L],v); }
  }
  for(int L=1;L<ND;L++){ buildspan(L); buildann(L); }
  for(int L=0;L<ND-1;L++){ pkey[L]=malloc((long)dom[L].n*NP); int v[NP]; for(int j=0;j<dom[L].n;j++){ for(int i=0;i<NP;i++) v[i]=dom[L].p[j][ci_[order[L]][i]]; key_of(L+1,v,pkey[L]+(long)j*NP); }
    sidx[L]=malloc(sizeof(int)*dom[L].n); for(int j=0;j<dom[L].n;j++) sidx[L][j]=j; KEYBASE=pkey[L]; KL_=annr[L+1]; qsort(sidx[L],dom[L].n,sizeof(int),keycmp); }
  fprintf(stderr,"m=%d order:",m); for(int i=0;i<ND;i++) fprintf(stderr," %d(%d)",order[i],dom[i].n); fprintf(stderr,"\n");
  int part[NP]={0}; rec(0,part);
  printf("m=%d t=%d N=%d ext:",m,T,NB); for(int a=5;a<argc;a++) printf(" %s",argv[a]); printf(" nodes:"); for(int i=0;i<=ND;i++) printf(" %ld",nodes[i]); printf(" solutions: %ld part %d/%d\n",nsol,PART,NPART);
}
