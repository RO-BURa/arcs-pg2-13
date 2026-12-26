// Generic enumerator of local excess patterns for a t-fold blocking set B of size N in PG(2,q), q prime.
// Pattern: e[0..q-1] (lines x=a, factor (x-a)) and e[q] (point at infinity, factor Y); sum d=N+q-(q+1)t; entries<=q+1-t.
// Condition: coefficients of S^{t-1} G at monomials X^a Y^b (a+b=N-1) with floor(a/q)+floor(b/q)<t vanish (S=X^qY-XY^q).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int Q,T,N,D,EMAX; long cnt=0,tot=0; int e[64]; int P[64][128]; FILE*out;
int nb; int bad[64]; int Sc[512]; int Sdeg;
int ok(int*g){ // g[i]: coeff of x^i = X^i Y^{D-i}
  for(int k=0;k<nb;k++){ int a=bad[k]; long s=0; for(int i=0;i<=D;i++){int j=a-i; if(j>=0&&j<=Sdeg) s+= (long)g[i]*Sc[j];} if(s%Q) return 0;} return 1; }
void rec(int k,int rem){
  if(k==Q){ if(rem>EMAX) return; e[Q]=rem; tot++;
    if(ok(P[Q])){cnt++; for(int i=0;i<=Q;i++) fprintf(out,"%d%c",e[i],i==Q?'\n':' ');} return;}
  for(int v=0;v<=EMAX&&v<=rem;v++){ e[k]=v; int tmp[128]; memcpy(tmp,P[k],sizeof(tmp));
    for(int t=0;t<v;t++){ int nt[128]={0}; for(int d=0;d<D;d++){ nt[d+1]=(nt[d+1]+tmp[d])%Q; nt[d]=(nt[d]+tmp[d]*(Q-k))%Q;} memcpy(tmp,nt,sizeof(tmp)); }
    memcpy(P[k+1],tmp,sizeof(tmp)); rec(k+1,rem-v); }
}
int main(int argc,char**argv){ Q=atoi(argv[1]);T=atoi(argv[2]);N=atoi(argv[3]); out=fopen(argv[4],"w");
  D=N+Q-(Q+1)*T; EMAX=Q+1-T;
  // S^{T-1}: coefficients in X-degree, total degree (Q+1)(T-1). S = X^Q Y - X Y^Q : X-degree Q coef 1, X-degree 1 coef -1
  Sdeg=(Q+1)*(T-1); memset(Sc,0,sizeof(Sc)); Sc[0]=1; int cur=0;
  for(int r=0;r<T-1;r++){ int n2[512]={0}; for(int i=0;i<=cur;i++) if(Sc[i]){ n2[i+Q]=(n2[i+Q]+Sc[i])%Q; n2[i+1]=(n2[i+1]+Q-Sc[i])%Q;} cur+=Q; memcpy(Sc,n2,sizeof(Sc)); }
  int tdeg=N-1; nb=0; for(int a=0;a<=tdeg;a++){int b=tdeg-a; if(a/Q+b/Q<T) bad[nb++]=a;}
  fprintf(stderr,"q=%d t=%d N=%d deg G=%d emax=%d bad monomials(X-deg):",Q,T,N,D,EMAX); for(int k=0;k<nb;k++) fprintf(stderr," %d",bad[k]); fprintf(stderr,"\n");
  memset(P,0,sizeof(P)); P[0][0]=1; rec(0,D); fclose(out); printf("total %ld allowed %ld\n",tot,cnt); }
