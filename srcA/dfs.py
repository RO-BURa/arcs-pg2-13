# Exact search in the projection (Radon) formulation for a t-fold blocking set of size N in PG(2,q), q prime,
# whose longest secant (m points) is the line at infinity; comp = points of L_inf outside B (contains 'oo').
# Directions in B use patterns from the allowed list (local polynomial condition); entry q is the value at L_inf.
import sys,time,os
import numpy as np
def comps(total,n,mx):
    if n==0:
        if total==0: yield ()
        return
    for v in range(min(total,mx)+1):
        for r in comps(total-v,n-1,mx): yield (v,)+r
def nullspace_rows(Mat,q):
    R=(Mat.T%q).astype(np.int64).copy(); piv=[]; r=0; ncol=R.shape[1]
    for c in range(ncol):
        p=None
        for i in range(r,R.shape[0]):
            if R[i,c]%q: p=i;break
        if p is None: continue
        R[[r,p]]=R[[p,r]]; R[r]=R[r]*pow(int(R[r,c]),q-2,q)%q
        for i in range(R.shape[0]):
            if i!=r and R[i,c]%q: R[i]=(R[i]-R[i,c]*R[r])%q
        piv.append(c); r+=1
        if r==R.shape[0]: break
    R=R[:r]; K=[]
    for f in [c for c in range(ncol) if c not in piv]:
        n=np.zeros(ncol,dtype=np.int64); n[f]=1
        for i,c in enumerate(piv): n[c]=(-R[i,f])%q
        K.append(n)
    return np.array(K,dtype=np.int64).reshape(-1,ncol)
def run(A,q,m,comp,t,N,label="",progress=False,dom_override=None):
    DIRS=list(range(q))+['oo']; NP=q*q; ND=q+1
    PTS=[(x,y) for x in range(q) for y in range(q)]
    CI={D:np.array([(x%q if D=='oo' else (y-D*x)%q) for (x,y) in PTS]) for D in DIRS}
    E=m-t; lo=N-(q+1)*t; hi=lo+q
    dom={}
    for D in DIRS:
        if D in comp: dom[D]=list(comps(lo-E,q,E))
        else: dom[D]=sorted(set(a[:q] for a in A if a[q]==E and max(a)<=E))
    if dom_override is not None: dom=dom_override     # positive controls only
    Bd=[D for D in DIRS if D not in comp]; Ed=[D for D in DIRS if D in comp]
    order=Bd[:2]+sorted(Ed,key=lambda D:len(dom[D]))+Bd[2:]
    D1,D2=order[0],order[1]
    def agl_canon(p):
        return min(tuple(r) for r in ([p[(pow(lam,q-2,q)*(c-b))%q] for c in range(q)] for lam in range(1,q) for b in range(q)))
    def shift_canon(p): return min(tuple(p[(c-b)%q] for c in range(q)) for b in range(q))
    doms=[sorted(set(agl_canon(p) for p in dom[D1])),sorted(set(shift_canon(p) for p in dom[D2]))]+[dom[D] for D in order[2:]]
    LIFT=[np.array([np.array(p)[CI[D]] for p in doms[i]],dtype=np.int64).reshape(-1,NP) for i,D in enumerate(order)]
    ANN=[]
    for d in range(ND+1):
        if d==ND: ANN.append(np.eye(NP,dtype=np.int64)); continue
        cols=[]
        for D in order[d:]:
            for c in range(q):
                v=np.zeros(NP,dtype=np.int64); v[CI[D]==c]=1; cols.append(v)
        ANN.append(nullspace_rows(np.array(cols).T,q))
    IDX=[]
    for d in range(ND):
        keys=(LIFT[d]@ANN[d+1].T)%q
        h={}
        for j in range(len(keys)): h.setdefault(keys[j].astype(np.int8).tobytes(),[]).append(j)
        IDX.append(h)
    target=np.full(NP,lo,dtype=np.int64)
    stats=[0]*(ND+1); sols=[]; t0=time.time()
    def rec(d,part):
        stats[d]+=1
        if d==ND:
            if np.all((part==lo)|(part==hi)): sols.append(part.copy())
            return
        key=((((target-part)%q)@ANN[d+1].T)%q).astype(np.int8).tobytes()
        for j in IDX[d].get(key,()):
            c=part+LIFT[d][j]
            if c.max()>hi: continue
            rec(d+1,c)
        if progress and d==1: print("  progress",label,stats,round(time.time()-t0),flush=True)
    rec(0,np.zeros(NP,dtype=np.int64))
    print("case",label,"m",m,"comp",comp,"order",order,"dom",[len(x) for x in doms],"nodes",stats,"sols",len(sols),"time",round(time.time()-t0,1),flush=True)
    return sols,stats
if __name__=='__main__':
    import argparse
    from cases import cases
    ap=argparse.ArgumentParser(); ap.add_argument('allowed'); ap.add_argument('q',type=int); ap.add_argument('t',type=int); ap.add_argument('N',type=int)
    ap.add_argument('--m',type=int,nargs='+',required=True); ap.add_argument('--cases',type=int,nargs='*'); ap.add_argument('-p',action='store_true')
    a=ap.parse_args()
    A=[tuple(map(int,l.split())) for l in open(a.allowed)]
    CS=cases(a.q,a.m)
    for ci in (a.cases if a.cases is not None else range(len(CS))):
        m,comp=CS[ci]; sols,_=run(A,a.q,m,comp,a.t,a.N,label=str(ci),progress=a.p)
        for s in sols: print("SOL",[i for i in range(a.q*a.q) if s[i]==s.max()],flush=True)
