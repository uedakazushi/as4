"""Six coefficient minors and one Veronese equation from the original additive table."""
from functools import cache, reduce
from math import prod
from first_I_ex313_additive_parent_table import S,SO,SZ,s,H,k,d,table,primitive,SUNITS

GATES=SUNITS+(s-H,)
B=s*(k*k-2*k)*(H-1)**2+H*(s-1)**2
OPEN=GATES+(k*k-2*k-1,H+1,s+1,s*H-1,B)


def monic(q):
    return q/q.leading_coefficient() if q else q


def parts(q,idx):
    out={}
    for m,v in q.to_dict().items():
        out.setdefault(m[idx],{})[m[:idx]+(0,)+m[idx+1:]]=v
    return {i:S.from_dict(z) for i,z in out.items()}


def cramer(a,b):
    return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]


def quartics():
    rows=table()
    ns=cramer(rows[0],rows[1]);g=reduce(lambda a,b:a.gcd(b),ns)
    assert primitive(g,GATES)==SO
    ns=[q/g for q in ns]
    assert primitive(ns[0],OPEN)==SO
    result=[]
    for row in rows[2:]:
        f=primitive(sum((a*b for a,b in zip(row,ns)),SZ),GATES)
        assert f.degrees()[3]==4
        p=parts(f,3)
        result.append([p.get(i,SZ) for i in range(5)])
    return result


def determinant(matrix):
    prev=SO;sign=1
    rows=[r.copy() for r in matrix]
    while len(rows)>1:
        choices=[(len(v),i,j) for i,row in enumerate(rows) for j,v in enumerate(row) if v]
        if not choices:
            return SZ
        _,i,j=min(choices)
        if i:
            rows[i],rows[0]=rows[0],rows[i];sign=-sign
        if j:
            for row in rows:
                row[j],row[0]=row[0],row[j]
            sign=-sign
        top=rows[0]
        rows=[[(top[0]*a-row[0]*b)/prev for a,b in zip(row[1:],top[1:])] for row in rows[1:]]
        prev=top[0]
    return sign*rows[0][0]


def substitute(q,idx,n,den):
    degree=q.degrees()[idx]
    return sum((c*n**i*den**(degree-i) for i,c in parts(q,idx).items()),SZ)


def center(q):
    for idx,n,den in ((0,s+1,s-1),(1,H+1,H-1),(2,k+1,SO)):
        q=substitute(q,idx,n,den)
    return monic(q)


def descend(q):
    # S/N=y, N²=v and (k_old-1)²=z. Here the output variable names remain s,H,k.
    raw=q.to_dict()
    p=min(m[0]+m[1] for m in raw)
    t=min(m[2] for m in raw)
    assert all((m[0]+m[1]-p)%2==(m[2]-t)%2==0 for m in raw)
    return S.from_dict({(m[0],(m[0]+m[1]-p)//2,(m[2]-t)//2,0):v for m,v in raw.items()})


@cache
def equations():
    raw=quartics()
    minors=[center(primitive(determinant(raw[:i]+raw[i+1:]),OPEN)) for i in range(6)]
    eq=[monic(descend(minors[i]+sign*minors[j])) for i,j in ((0,4),(1,3),(2,5)) for sign in (1,-1)]
    # For four rows, either all cofactors vanish or form the line (1,d,d²,d³,d⁴).
    vec=[(-1)**j*determinant([r[:j]+r[j+1:] for r in raw[:4]]) for j in range(5)]
    g=reduce(lambda a,b:a.gcd(b),vec)
    assert primitive(g,OPEN)==SO
    vec=[f/g for f in vec]
    rel=center(primitive(vec[0]*vec[2]-vec[1]*vec[1],OPEN))
    sectors=[{} for i in range(4)]
    for m,v in rel.to_dict().items():
        sectors[(m[0]+m[1])%2+2*(m[2]%2)][m]=v
    return eq,[descend(S.from_dict(f)) for f in sectors if f]
