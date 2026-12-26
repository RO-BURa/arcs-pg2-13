# Independent checks of a pattern list for t-fold blocking sets of size N in PG(2,q).
# (1) For listed patterns, the binary form H = prod_M l_M^{t-1+e_M} (l_a = X - aY, l_oo = Y), expanded directly
#     (no use of S = X^qY - XY^q), lies in (X^q, Y^q)^t: every monomial X^i Y^j with nonzero coefficient has
#     floor(i/q)+floor(j/q) >= t.
# (2) Random compositions: the same test agrees with membership in the list.
# (3) The list is closed under PGL(2,q) acting on the pencil.
import sys,random
import numpy as np
fn,q,t,N=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]); nsample=int(sys.argv[5]) if len(sys.argv)>5 else 0
d=N+q-(q+1)*t; emax=q+1-t
A=np.loadtxt(fn,dtype=np.int64); print("patterns",len(A),"degree",d)
assert A.shape[1]==q+1 and (A.sum(1)==d).all() and A.max()<=emax
def inIt(e):
    # H as array over X-degree (total degree fixed = sum of exponents)
    h=np.zeros(1,dtype=np.int64); h[0]=1
    for a in range(q+1):
        for _ in range(t-1+int(e[a])):
            n=np.zeros(len(h)+1,dtype=np.int64)
            if a==q: n[:-1]+=h               # times Y: X-degree unchanged
            else: n[1:]+=h; n[:-1]-=a*h      # times (X - aY)
            h=n%q
    deg=len(h)-1
    return all(h[i]==0 or (i//q+(deg-i)//q)>=t for i in range(deg+1))
idx=range(len(A)) if nsample==0 else random.Random(5).sample(range(len(A)),nsample)
cnt=0
for i in idx:
    assert inIt(A[i]),A[i]; cnt+=1
print("listed patterns checked by direct expansion:",cnt,"all in I^t")
S=set(map(tuple,A.tolist())); rnd=random.Random(7); tested=0; inS=0; bad=0
while tested<200000:
    e=[0]*(q+1)
    for _ in range(d): e[rnd.randrange(q+1)]+=1
    if max(e)>emax: continue
    tested+=1; o=inIt(e); inS+=o
    if o!=(tuple(e) in S): bad+=1
print("random compositions",tested,"satisfying",inS,"mismatches",bad)
P1=list(range(q))+['oo']
def mob(g,x):
    a,b,c,dd=g
    if x=='oo': return 'oo' if c==0 else a*pow(c,q-2,q)%q
    den=(c*x+dd)%q; return 'oo' if den==0 else (a*x+b)*pow(den,q-2,q)%q
ix={x:i for i,x in enumerate(P1)}
perms=set()
for a in range(q):
  for b in range(q):
    for c in range(q):
      for dd in range(q):
        if (a*dd-b*c)%q: perms.add(tuple(ix[mob((a,b,c,dd),x)] for x in P1))
assert len(perms)==q*(q*q-1)
w=(emax+1)**np.arange(q+1,dtype=np.int64)
codes=set((A@w).tolist())
for perm in perms:
    B=np.zeros_like(A); B[:,list(perm)]=A
    assert set((B@w).tolist())<=codes,"NOT CLOSED"
print("closed under all",len(perms),"elements of PGL(2,%d)"%q)
print("max excess",A.max())
