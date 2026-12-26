#!/usr/bin/env python3
"""Exact T(n)=max tau(G), tau=clique transversal number (maximal cliques, |C|>=2).
Decision tau(G)>=k encoded as MILP feasibility (HiGHS):
edge vars x_e; for every H with |H|=k-1 and every C subset of V\\H, |C|>=2,
selector s_{H,C}: s<=x_e for e inside C (C a clique);
s <= sum_{c in C}(1-x_{v,c}) for v not in C (C maximal);
sum_C s_{H,C} >= 1 (some maximal clique avoids H).
Feasible iff some G has tau>=k. Infeasibility is solver-trusted (declared).
Symmetry breaking: degrees nonincreasing."""
import csv, itertools, sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

def feasible(n,k,time_limit=600):
    if k>n: return False,None,0.0
    edges=[(i,j) for i in range(n) for j in range(i+1,n)]
    ei={e:t for t,e in enumerate(edges)}; E=len(edges)
    sels=[]
    for H in itertools.combinations(range(n),k-1):
        rest=[v for v in range(n) if v not in H]
        for sz in range(2,len(rest)+1):
            for C in itertools.combinations(rest,sz): sels.append((H,C))
    S=len(sels)
    rows=[]
    # build constraint list as (dict var->coef, lb, ub)
    cons=[]
    byH={}
    for si,(H,C) in enumerate(sels):
        byH.setdefault(H,[]).append(si)
        for a,b in itertools.combinations(C,2):
            cons.append(({E+si:1,ei[(a,b)]:-1},-np.inf,0))
        for v in range(n):
            if v in C: continue
            d={E+si:1}
            for c in C: d[ei[tuple(sorted((v,c)))]]=d.get(ei[tuple(sorted((v,c)))],0)+1
            cons.append((d,-np.inf,len(C)))  # s + sum x_{v,c} <= |C|
    for H,idxs in byH.items():
        cons.append(({E+si:1 for si in idxs},1,np.inf))
    for v in range(n-1):
        d={}
        for (i,j) in edges:
            if i==v or j==v: d[ei[(i,j)]]=d.get(ei[(i,j)],0)+1
            if i==v+1 or j==v+1: d[ei[(i,j)]]=d.get(ei[(i,j)],0)-1
        cons.append((d,0,np.inf))
    A=lil_matrix((len(cons),E+S),dtype=float); lb=np.empty(len(cons)); ub=np.empty(len(cons))
    for r,(d,lo,hi) in enumerate(cons):
        for var,coef in d.items(): A[r,var]=coef
        lb[r],ub[r]=lo,hi
    t=time.time()
    res=milp(np.zeros(E+S),integrality=np.ones(E+S),bounds=Bounds(0,1),
             constraints=LinearConstraint(A.tocsr(),lb,ub),
             options={'mip_rel_gap':0,'time_limit':time_limit})
    dt=time.time()-t
    print(f"n={n} k={k} selectors={S} status={res.status} time={dt:.1f}s {res.message}",flush=True)
    if res.status==2: return False,None,dt   # infeasible
    if res.status!=0 or res.x is None: return None,None,dt
    G=[edges[i] for i in range(E) if res.x[i]>0.5]
    return True,G,dt

def tau_brute(n,G):
    adj={v:set() for v in range(n)}
    for i,j in G: adj[i].add(j); adj[j].add(i)
    cliques=[]
    for sz in range(2,n+1):
        for C in itertools.combinations(range(n),sz):
            if all(b in adj[a] for a,b in itertools.combinations(C,2)):
                if all(any(v not in adj[c] for c in C) for v in range(n) if v not in C):
                    cliques.append(C)
    for k in range(n+1):
        for H in itertools.combinations(range(n),k):
            if all(set(H)&set(C) for C in cliques): return k,cliques
    return n,cliques

def tf_witness(n,a,time_limit=300):
    """Triangle-free graph, alpha<=a, min degree>=1, via MILP feasibility."""
    edges=[(i,j) for i in range(n) for j in range(i+1,n)]
    ei={e:t for t,e in enumerate(edges)}; E=len(edges); cons=[]
    for tri in itertools.combinations(range(n),3):
        cons.append(({ei[tuple(sorted(p))]:1 for p in itertools.combinations(tri,2)},-np.inf,2))
    for S in itertools.combinations(range(n),a+1):
        cons.append(({ei[tuple(sorted(p))]:1 for p in itertools.combinations(S,2)},1,np.inf))
    for v in range(n):
        cons.append(({ei[e]:1 for e in edges if v in e},1,np.inf))
    A=lil_matrix((len(cons),E)); lb=np.empty(len(cons)); ub=np.empty(len(cons))
    for r,(d,lo,hi) in enumerate(cons):
        for kk,v in d.items(): A[r,kk]=v
        lb[r],ub[r]=lo,hi
    res=milp(np.zeros(E),integrality=np.ones(E),bounds=Bounds(0,1),
             constraints=LinearConstraint(A.tocsr(),lb,ub),
             options={'time_limit':time_limit})
    print(f"tf_witness n={n} a={a} status={res.status}",flush=True)
    assert res.status==0
    return [edges[i] for i in range(E) if res.x[i]>0.5]

def egt_upper(n):
    import math
    return math.floor(n-math.sqrt(2*n)+math.sqrt(2)+1e-9)

def main(out="data/T_table.csv"):
    rows=[]
    # n=4..8: exact by selector-MILP infeasibility at k=T+1 (solver-trusted)
    for n in range(4,9):
        k=egt_upper(n)
        feas,G,_=feasible(n,k)
        assert feas
        feas2,_,_=feasible(n,k+1)
        assert feas2 is False
        tval,_=tau_brute(n,G); assert tval==k
        rows.append(dict(n=n,T_lower=k,T_upper=k,exact="yes",
                         witness=" ".join(f"{i}-{j}" for i,j in G)))
        print(rows[-1],flush=True)
    # n=9: lower witness (triangle-free alpha<=4), EGT upper 6; exact not claimed
    G=tf_witness(9,4); tval,_=tau_brute(9,G)
    rows.append(dict(n=9,T_lower=tval,T_upper=egt_upper(9),exact="no",
                     witness=" ".join(f"{i}-{j}" for i,j in G)))
    print(rows[-1],flush=True)
    # n=10..13: triangle-free witness alpha=4 gives tau=n-4=EGT upper
    for n in range(10,14):
        G=tf_witness(n,4); tval,_=tau_brute(n,G)
        assert tval==n-4==egt_upper(n),(n,tval,egt_upper(n))
        rows.append(dict(n=n,T_lower=tval,T_upper=egt_upper(n),exact="yes",
                         witness=" ".join(f"{i}-{j}" for i,j in G)))
        print(rows[-1],flush=True)
    with open(out,"w",newline="") as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0].keys())); wr.writeheader(); wr.writerows(rows)

if __name__=="__main__":
    main()
