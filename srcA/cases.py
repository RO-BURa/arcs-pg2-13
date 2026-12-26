# Case representatives: (14-m)-subsets of PG(1,q) (points of the longest secant outside B) up to PGL(2,q),
# each mapped so that it contains the point at infinity 'oo'.
import itertools
def P1(q): return list(range(q))+['oo']
def mob(g,t,q):
    a,b,c,d=g
    if t=='oo': return 'oo' if c%q==0 else a*pow(c,q-2,q)%q
    num=(a*t+b)%q; den=(c*t+d)%q
    return 'oo' if den==0 else num*pow(den,q-2,q)%q
def pgl(q):
    G=[]
    for a in range(q):
        for b in range(q):
            for c in range(q):
                for d in range(q):
                    if (a*d-b*c)%q==0: continue
                    # normalise: first nonzero of (a,b,c,d) equal to 1
                    f=next(x for x in (a,b,c,d) if x)
                    if f==1: G.append((a,b,c,d))
    assert len(G)==q*(q*q-1)
    return G
def key(s): return tuple(sorted(s,key=lambda x: 10**6 if x=='oo' else x))
def orbit_reps(k,q):
    G=pgl(q); seen=set(); reps=[]
    for s in itertools.combinations(P1(q),k):
        ks=key(s)
        if ks in seen: continue
        orb=set(key([mob(g,t,q) for t in s]) for g in G)
        seen|=orb
        rep=min((o for o in orb if 'oo' in o), key=lambda o: [10**6 if x=='oo' else x for x in o])
        reps.append((rep,len(orb)))
    from math import comb
    assert sum(n for _,n in reps)==comb(q+1,k)
    return reps
def cases(q,mlist):
    out=[]
    for m in mlist:
        for rep,_ in orbit_reps(q+1-m,q): out.append((m,rep))
    return out
if __name__=='__main__':
    import sys
    q=int(sys.argv[1]); ms=[int(x) for x in sys.argv[2:]]
    for i,(m,c) in enumerate(cases(q,ms)): print(i,m,c)
