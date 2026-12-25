"""Verification of the finite systems in LOCAL.md. Uses only the standard library."""
import sys
from pathlib import Path
from collections import Counter
from itertools import combinations_with_replacement
import json
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D))
from tangent import p,ed,dot,test,val,null
assert __debug__
def verify():
    U=sorted({min(tuple(sorted(i*j%p for i in u)) for j in range(1,p))
        for u in combinations_with_replacement(range(p),6) if u[-1] and not sum(u)%p and not dot(u,u)})
    rows=[]
    for u in U:
        R=test(u)
        R.pop('allker',None)
        if R['order']==1:assert R['kernel']==0
        if R['order']==2:
            assert R['kernel']==3
            i,j=next((i,j)for i,j in ed if i!=j and u[i]==u[j])
            a=u[i];assert a
            x=[z for l,z in enumerate(u)if l not in (i,j)]
            t=[(z+a)%p for z in x]
            L=[[1]*4,x]
            for b in sorted(set(v*v%p for v in t)):
                L.append([v if v*v%p==b else 0 for v in t])
            assert not null(L)
            R.update(lifted_weights=t,final=L)
        if R['order']<=2:rows.append(R)
    assert len(U)==17 and Counter(v['order']for v in rows)=={1:3,2:6}
    print('Rank-one shapes',len(U),'checked',len(rows))
    for v in rows:print(v['u'],v['order'],v['kernel'],v.get('lifted_weights',''))
    return rows
if __name__=='__main__':
    rows=verify()
    if len(sys.argv)>1:
        q=D/sys.argv[1]
        if q.exists():assert json.loads(q.read_text())==json.loads(json.dumps(rows))
        else:q.write_bytes((json.dumps(rows,indent=1)+'\n').encode())
