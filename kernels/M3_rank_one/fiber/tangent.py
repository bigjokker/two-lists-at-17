"""Rank-one reductions at p=17. Measure how much first differences are constrained."""
from itertools import combinations_with_replacement,combinations,permutations,product
from collections import defaultdict,Counter
from math import prod,factorial
from pathlib import Path
import json
p=17
ed=list(combinations_with_replacement(range(6),2))
def val(i,j):return ed.index(tuple(sorted((i,j))))
def null(M):
    n=len(M[0])
    A=[list(v)for v in M];B=[]
    for j in range(n):
        loc=next((i for i in range(len(B),len(A)) if A[i][j]%p),None)
        if loc is None:continue
        c=len(B)
        A[loc],A[c]=A[c],A[loc]
        h=pow(A[c][j],-1,p)
        v=A[c]=[h*a%p for a in A[c]]
        for i,r in enumerate(A):
            if i!=c and r[j]%p:A[i]=[(a-b*r[j])%p for a,b in zip(r,v)]
        B.append(j)
    return [[int(i==j)if i not in B else -A[B.index(i)][j]%p for i in range(n)] for j in range(n) if j not in B]
def dot(x,y):return sum(a*b for a,b in zip(x,y,strict=True))%p
def test(u):
    M=[];L=defaultdict(list)
    for i in range(6):
        for x in ([1]*6,u):
            v=[0]*21
            for j,a in enumerate(x):v[val(i,j)]=a
            M.append(v)
        for j in range(i,6):
            r=[0]*21
            r[val(i,i)]=1
            if i!=j:
                r[val(i,j)]=2
                r[val(j,j)]=1
            label=(u[i] if i==j else u[i]+u[j])
            L[i!=j,label**2%p].append(r)
    M.append([int(i==j)for i,j in ed])
    assert len(null(M))==9
    M0=M[::2][:-1]+[M[-1]]
    U=null([[1]*6,u])
    assert len(U)==4
    # Restrict H symmetrically to 1^perp intersect u^perp.
    T=[[x[i]*y[j]+(x[j]*y[i] if i!=j else 0) for i,j in ed] for x,y in combinations_with_replacement(U,2)]
    assert len(null(M+T))==4
    M.extend(list(map(sum,zip(*g)))for g in L.values())
    M0.extend(list(map(sum,zip(*g)))for g in L.values())
    K=null(M)
    count=prod(factorial(n) for n in Counter(u).values())
    if tuple(sorted(-i%p for i in u))==u:count*=2
    ans={'u':u,'order':count,'kernel':len(K),'allker':len(null(M0)),'vertical':len(null(M+T)),'fibers':[len(g)for g in L.values()]}
    if count==1 or len(K)<=2:
        assert len(K)<=4
        hist=Counter()
        for i in range(len(K)):
            for b in product(range(p),repeat=i):
                v=[sum(a*c for a,c in zip(b+(1,),h))%p for h in zip(*K)]
                A=[[sum(x[r]*v[val(r,s)]*y[s]for r,s in product(range(6),repeat=2))%p for x in U]for y in U]
                hist[4-len(null(A))]+=1
        ans.update(hist=dict(hist))
    return ans
def study():
    seen=set()
    for u in combinations_with_replacement(range(p),6):
        if not u[-1]or sum(u)%p or dot(u,u):continue
        seen.add(min(tuple(sorted(i*j%p for i in u))for j in range(1,p)))
    out=[test(u) for u in sorted(seen)]
    for v in out:print(*v['u'],'|',v['order'],v['kernel'],v['allker'],v.get('hist',''))
    print('shapes',len(out))
    return out
if __name__=='__main__':Path(__file__).with_name('TANGENT.json').write_text(json.dumps(study(),indent=1)+'\n')
