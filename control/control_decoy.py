# Positive control for srcA/dfs.py: a known t-fold blocking set B of size N (lines in general position plus points),
# its true excess vectors in every direction mixed with random decoys; run() must return solutions, and each
# solution must be a genuine t-fold blocking set of size N containing the points of B on L_inf.
import sys,os,random
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','srcA'))
import numpy as np, dfs
q=13
def norm(v):
    v=[a%q for a in v]
    for a in v:
        if a: inv=pow(a,q-2,q); return tuple(x*inv%q for x in v)
def on(p,l): return (p[0]*l[0]+p[1]*l[1]+p[2]*l[2])%q==0
P=sorted(set(norm((a,b,c)) for a in range(q) for b in range(q) for c in range(q) if (a,b,c)!=(0,0,0)))
LINES=P
kind=sys.argv[1]; NDEC=int(sys.argv[2]); random.seed(int(sys.argv[3]) if len(sys.argv)>3 else 1)
if kind=='t3':   # 4 lines in general position (none is z=0) + 2 vertices of the diagonal triangle: 52 points, t=3
    L4=[(1,0,0),(0,1,0),(1,1,1),(1,2,3)]; t=3
    B={p for p in P if any(on(p,l) for l in L4)}
    V=[norm(np.cross(L4[i],L4[j]).tolist()) for i in range(4) for j in range(i+1,4)]
    diag=[]
    for i in range(6):
        for j in range(i+1,6):
            l=norm(np.cross(V[i],V[j]).tolist())
            if l not in L4 and l not in diag: diag.append(l)
    assert len(diag)==3
    dp=[norm(np.cross(diag[i],diag[j]).tolist()) for i in range(3) for j in range(i+1,3)]
    B|={dp[0],dp[1]}
elif kind=='t2':  # 3 lines in general position + 1 point... use triangle (3 lines): 39 points, t=2
    L3=[(1,0,0),(0,1,0),(1,1,1)]; t=2
    B={p for p in P if any(on(p,l) for l in L3)}
N=len(B)
assert all(sum(1 for p in P if on(p,l) and p in B)>=t for l in LINES)
Linf=(0,0,1)
m=sum(1 for p in B if on(p,Linf))
DIRS=list(range(q))+['oo']
def dirpt(D): return norm((0,1,0)) if D=='oo' else norm((1,D,0))
comp=tuple(D for D in DIRS if dirpt(D) not in B)
def affline(D,c): return (1,0,(-c)%q) if D=='oo' else (D,(-1)%q,c)   # x=c  /  y = D x + c
def excess(l): return sum(1 for p in P if on(p,l) and p in B)-t
true={D:tuple(excess(affline(D,c)) for c in range(q)) for D in DIRS}
# Each domain is closed under c -> lam*c + b (the search normalises the first two directions under this group,
# which acts on every direction's intercepts through translations and homotheties of AG(2,q)).
def aglorbit(v): return {tuple(v[(pow(lam,q-2,q)*(c-b))%q] for c in range(q)) for lam in range(1,q) for b in range(q)}
dom={}
for D in DIRS:
    s=sum(true[D]); S=set(aglorbit(true[D])); k=0
    while k<NDEC-1:
        v=[0]*q
        for _ in range(s): v[random.randrange(q)]+=1
        if tuple(v) not in S: S|=aglorbit(v); k+=1
    dom[D]=sorted(S)
dom_sizes=None
print("control",kind,"N",N,"t",t,"m(L_inf)",m,"comp",comp,"decoy orbits per direction",NDEC-1,"domain sizes",[len(dom[D]) for D in DIRS])
sols,stats=dfs.run([],q,m,comp,t,N,label="control",dom_override=dom)
lo=N-(q+1)*t; hi=lo+q
PTS=[(x,y) for x in range(q) for y in range(q)]
binf={p for p in B if on(p,Linf)}
good=0
for s in sols:
    S={norm((x,y,1)) for i,(x,y) in enumerate(PTS) if s[i]==hi}|binf
    ok=len(S)==N and all(sum(1 for p in P if on(p,l) and p in S)>=t for l in LINES)
    good+=ok
print("solutions",len(sols),"genuine",good)
assert len(sols)>=1 and good==len(sols)
