"""Support check for the six-coordinate rank-one lemma. Python 3.10+, no packages."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from math import comb
import json,sys
assert __debug__
p=17
def neg(x):return tuple(sorted((-v)%p for v in x))
def canon(x):return min(x,neg(x))
def bin0(u):return min(u%p,-u%p)
def labels(x,m):
    return tuple(sorted(a*a%m for a in x)),tuple(sorted((a+b)**2%m for a,b in combinations(x,2)))
def support():
    seen={};counts=Counter();tris=set();tested=0;flips=0
    for x in combinations_with_replacement(range(p),6):
        tested+=1
        if sum(x)%p or sum(a*a for a in x)%p or not x[-1]:continue
        y=canon(x)
        k=labels(x,p)
        assert seen.setdefault(k,y)==y
        U=list(x[x.count(0):]);n=len(U)
        assert n>=4
        paired=[t for t in U if (-t)%p in U]
        counts[n,bool(paired)]+=1
        if n==6:
            for m in (2,4):
                for I in combinations(range(6),m):
                    T=[U[i] for i in I]
                    if sorted(T)!=list(neg(T)):continue
                    R=T if m==2 else [U[i]for i in range(n)if i not in I]
                    assert len(R)==2 and sum(R)%p==0
                    flips+=1
            continue
        if paired:
            a=paired[0]
            V=sorted(u*pow(a,-1,p)%p for u in U)
            V.remove(1);V.remove(16)
            if n==5:
                tris.add(tuple(V));assert V in ([2,7,8],[9,10,15])
                # Up to inversion only the +1 lift can contribute the bin 3 with a known lift.
                if V==[2,7,8]:
                    assert [(t,b)for t,b in product((1,-1),V)if bin0(t+b)==3]==[(1,2)]
                    assert all(bin0(t)!=3 for t in (1,2,7,8))
            else:
                assert n==4 and V==[4,13]
                Q=[1,-1,4,-4,0,0]
                assert sorted((a,b)for a,b in combinations(Q,2)if bin0(a+b)==5)==[(-1,-4),(1,4)]
                assert len([1 for a,b in combinations(Q,2)if bin0(a+b)==1])==4
    assert tested==comb(22,6)
    assert tris=={(2,7,8),(9,10,15)}
    assert all((a*a+3)%p for a in range(p))
    for a in range(1,p):
        adj={v:set()for v in range(p)}
        for j in range(1,p):
            u,v=(j-a)%p,(j+a)%p
            adj[u].add(v);adj[v].add(u)
        seen0={0}
        for i in range(p):seen0|=set().union(*(adj[v] for v in seen0))
        assert len(seen0)==p
    return dict(checked=tested,support_counts=sorted((k,t,v)for (k,t),v in counts.items()),orbits=len(seen),flip_cases=flips,steps=16)
def lift_controls():
    # Test every lift of the two nonunit entries at level two, for two
    # distinct four-unit configurations. Compare all compatible orientations.
    m=p**2
    tests=[]
    for base in [(1,16,4,13),(1,33,38,64),(1,33,38,30)]:
        # Last two coordinates on the initial side sum to minus the units.
        assert sum(base)%p==0 and sum(t*t for t in base)%p==0
        values={}
        n=0
        for signs in product((-1,1),repeat=4):
            V=[z*s%m for s,z in zip(signs,base)]
            if sum(V)%p:continue
            for t in range(0,m,p):
                x=tuple(sorted(V+[t,(-t-sum(V))%m]))
                y=min(x,tuple(sorted(-v%m for v in x)))
                k=labels(x,m)
                assert values.setdefault(k,y)==y
                n+=1
        tests.append([base,n,len(values)])
    return tests
if __name__=='__main__':
    z=dict(support=support(),examples=lift_controls())
    print(z)
    if len(sys.argv)==2:
        out=Path(__file__).parent/sys.argv[1]
        if out.exists():assert json.loads(out.read_text())==json.loads(json.dumps(z))
        else:out.write_bytes((json.dumps(z,indent=1)+'\n').encode())
