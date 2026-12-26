#!/usr/bin/env python3
"""Adversarial verification for #610, independent of the MILP encodings.
1. Brute force over ALL labelled graphs n=4,5,6 reproduces T(n).
2. Every witness tau recomputed from maximal cliques (definition) equals
   T_lower; EGT upper floor(n-sqrt(2n)+sqrt2) equals T_upper.
3. Negative control: tampered T_lower rejected."""
import csv, itertools, math, sys
sys.path.insert(0,"code")
from compute_T import tau_brute

def parse(s): return [tuple(map(int,e.split("-"))) for e in s.split()]
with open("data/T_table.csv") as f: rows=list(csv.DictReader(f))
ok=True
for row in rows:
    n=int(row['n']); G=parse(row['witness'])
    tval,_=tau_brute(n,G)
    upper=math.floor(n-math.sqrt(2*n)+math.sqrt(2)+1e-9)
    match=(tval==int(row['T_lower']) and upper==int(row['T_upper']))
    print(f"n={n} tau(witness)={tval} EGTupper={upper} exact={row['exact']} match={match}")
    ok&=match
for n in (4,5,6):
    edges=[(i,j) for i in range(n) for j in range(i+1,n)]
    best=0
    for mask in range(1<<len(edges)):
        G=[edges[i] for i in range(len(edges)) if mask>>i&1]
        best=max(best,tau_brute(n,G)[0])
    tab=[int(r['T_lower']) for r in rows if int(r['n'])==n][0]
    print(f"brute all graphs n={n}: T={best} table={tab} match={best==tab}")
    ok&=best==tab
row=rows[-1]; G=parse(row['witness'])
detected=tau_brute(int(row['n']),G)[0]!=int(row['T_lower'])+1
print("negative control detected:",detected); ok&=detected
print("PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
