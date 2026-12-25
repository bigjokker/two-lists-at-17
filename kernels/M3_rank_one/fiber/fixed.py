"""Recover invariant blocks over Z_17 via reduction in the 8 large shapes."""
from collections import Counter,defaultdict
from itertools import permutations,combinations_with_replacement
from pathlib import Path
from math import prod
import sys,json
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D))
from tangent import p,null,dot
E=[(i,j) for i in range(6) for j in range(i+1,6)]
def data(u):
    group=[g for g in permutations(range(6)) if any(all(u[g[i]]==s*u[i]%p for i in range(6))for s in [1,-1])]
    # Symmetric row-zero forms use one coefficient per edge, by the off-diagonal entries.
    inds=[min(tuple(sorted((g[i],g[j]))) for g in group) for i,j in E]
    orb=sorted(set(inds))
    labels=defaultdict(list)
    for i in range(6):
        for j in range(i,6):
            M={i,j}
            k=(len(M),sum(u[t]for t in M)**2%p)
            labels[k].append(''.join(map(str,sorted(M))))
    A=[]
    for row in labels.values():
        A.append([sum((str(i) in s)^(str(j) in s) for s in row for k,(i,j) in enumerate(E) if inds[k]==o) for o in orb])
    r=len(orb)-len(null(A))
    if len(group)>=4:assert r==len(orb)
    return dict(u=u,order=len(group),orbits=len(orb),rank=r,classes=list(labels.values()))
def run():
    U=sorted({min(tuple(sorted(i*j%p for i in u))for j in range(1,p))
             for u in combinations_with_replacement(range(p),6)if u[-1] and sum(u)%p==0 and not dot(u,u)})
    out=[]
    for u in U:
        row=data(u)
        # Number of inequivalent unit multiples of u u^t under vertex permutations.
        scalars={j*j%p for j in range(1,p) if sorted(i*j%p for i in u)==list(u)}
        n=(p-1)//len(scalars)
        row['orbit_count']=n
        out.append(row)
        if row['order']>=4:print(u,row['order'],row['rank'],n)
    count=Counter()
    for t in out:count[t['order']]+=t['orbit_count']
    print(count)
    assert len(out)==17 and sum(count.values())==264
    return out
if __name__=='__main__':
    report=run()
    if len(sys.argv)>1:
        q=D/sys.argv[1]
        if q.exists():assert json.loads(q.read_text())==json.loads(json.dumps(report))
        else:q.write_bytes((json.dumps(report,indent=1)+'\n').encode())
