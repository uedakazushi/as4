"""Gaussian coefficient calculations for a one-sided transverse B2s parent."""
from functools import cache,reduce
from itertools import combinations

from flint import fmpq,fmpq_mpoly_ctx
from sympy import QQ_I,Rational
from sympy.polys.groebnertools import _buchberger
from sympy.polys.rings import ring

import scalar_quarter_b2s_ordinary_transverse as native

R=fmpq_mpoly_ctx.get(('A','B','a','q','H','D','e','j','ii'))
A,B,a,q,H,D,e,j,I=V=R.gens()
Z,O=R.constant(0),R.constant(1)
mod=I*I+1
gates=(q,e,j-1,j+1)
first_six=tuple(range(6))


def ev(f,points):
    return f.compose(*points)%mod


def at(f,n,value):
    return ev(f,[value if n==m else x for m,x in enumerate(V)])


def quotient(f,g):
    conj=g.compose(*V[:-1],-I)
    n=f*conj%mod;d=g*conj%mod
    return None if n%d else n/d


def strip(f,units):
    if f:
        for v in units:
            while (g:=quotient(f,v)) is not None:f=g
    return f


def strip_vector(row,units):
    assert any(row)
    for v in units:
        while all(quotient(f,v) is not None for f in row):
            row=[quotient(f,v) for f in row]
    return row


def unit(f,units):
    return bool(f) and max(strip(f,units).degrees()[:-1])==0


def determinant(M):
    if len(M)==1:return M[0][0]
    return sum(((-1)**k*v*determinant([r[:k]+r[k+1:] for r in M[1:]])
                for k,v in enumerate(M[0])),Z)%mod


def affine(f,variables):
    cs=[f.derivative(V.index(v)) for v in variables]
    rem=(f-sum((c*v for c,v in zip(cs,variables)),Z))%mod
    assert all(p.degrees()[V.index(v)]<=0 for p in cs+[rem] for v in variables)
    return cs+[rem]


def small_ring(forms):
    inds=[k for k in range(8) if any(f.degrees()[k]>0 for f in forms)]
    S,*_=ring([R.names()[k] for k in inds],QQ_I,'grevlex')
    def project(f):
        terms={}
        for m,c in f.to_dict().items():
            t=tuple(m[k] for k in inds);assert sum(t)+m[-1]==sum(m) and m[-1]<=1
            n=Rational(str(c))
            coef=QQ_I.dtype(0,n) if m[-1] else QQ_I.dtype(n,0)
            terms[t]=terms.get(t,QQ_I.zero)+coef
        return S.from_dict(terms)
    def lift(f):
        terms={}
        for m,c in f.to_dict().items():
            ex=[0]*9
            for k,n in zip(inds,m):ex[k]=n
            if c.x:terms[tuple(ex)]=fmpq(str(c.x))
            if c.y:ex[-1]=1;terms[tuple(ex)]=fmpq(str(c.y))
        return R.from_dict(terms)
    return S,project,lift


def contains(forms,target,units):
    forms=[strip(f,units) for f in forms if f]
    target=strip(target,units)
    if not target:return
    S,project,_=small_ring(forms+[target]+list(units))
    basis=_buchberger([project(f) for f in forms],S)
    gate=reduce(lambda x,y:x*project(y),units,S.one)
    rem=project(target)
    for _ in range(5):
        rem=rem.rem(basis)
        if not rem:return
        rem*=gate
    assert not rem


def relation(rows):
    weights=[(-1)**n*determinant(rows[:n]+rows[n+1:]) for n in range(4)]
    assert any(weights)
    S,project,lift=small_ring(weights)
    ws=[project(f) for f in weights]
    gcd=reduce(lambda x,y:x.gcd(y),ws)
    ans=[lift(v.exquo(gcd)) for v in ws]
    assert all(not sum((v*r[k] for v,r in zip(ans,rows)),Z)%mod for k in range(3))
    return ans[-1]


def lift_parent(p):
    return p.compose(A,B,a,H,a-q,D,e,I,j)%mod


@cache
def phase():
    fixed,steps,rows=native.incidence(False)
    vals={6:O}
    for col,old in reversed(steps):
        row=[lift_parent(f) for f in old]
        den=row[col];num=-sum((row[k]*v for k,v in vals.items()),Z)%mod
        assert unit(den,gates)
        vals={k:t*den%mod for k,t in vals.items()};vals[col]=num
        vals=dict(zip(vals,strip_vector(list(vals.values()),gates)))
    ph={native.free[n]:f for n,f in vals.items() if n!=6}
    ph.update({k:lift_parent(v)*vals[6]%mod for k,v in fixed.items()})
    ph[2]+=ph[1]
    M=[[sum((f.compose(A,B)*ph[k] for k,f in enumerate(col)),Z)%mod
       for col in row] for row in native.matrix()]
    return {n:strip(lift_parent(f),gates) for n,f in rows.items()},M


@cache
def linear_rows():
    ff=phase()[0];rows=[ff[8]+a*ff[10],ff[10],ff[13],ff[19]]
    return [affine(at(f,0,A+a*B),(A,B,H,D)) for f in rows]


def center(spacing):
    return [-a**3+3*a*spacing-3*a-spacing**2+spacing,
            3*a*a-3*a*spacing+spacing**2-spacing+1,
            a*a-3*a*spacing/2+a+spacing**2/2-spacing/2,-(a-1)*(a-spacing/2)]


@cache
def direction():
    rows=linear_rows()[:3]
    v=[(-1)**k*determinant([r[:k]+r[k+1:4] for r in rows]) for k in range(4)]
    return strip_vector(v,gates)


def parent_points(base,deviation):
    c0=center(base[3])
    C,b,h,d=[(f+g)%mod for f,g in zip(c0,deviation)]
    return (C+a*b,b,a,base[3],h,d,base[6],base[7],I)


def line_points():
    return parent_points(V,[A*t for t in direction()])


def borders(points,units,all_borders=False):
    ff,M=phase();F={n:strip(ev(f,points),units) for n,f in ff.items()}
    assert not any(f for n,f in F.items() if n not in (12,18))
    cols=tuple(combinations(range(6,12),2)) if all_borders else ((9,11),(10,11))
    ids=sorted(set(first_six).union(*cols))
    keys=list(combinations(ids,2))
    entries=strip_vector([ev(M[i][j],points) for i,j in keys],units)
    mm=dict(zip(keys,entries))
    @cache
    def pf(t):
        if not t:return O
        return sum(((-1)**(k+1)*mm[t[0],t[k]]*pf(t[1:k]+t[k+1:])
                    for k in range(1,len(t))),Z)%mod
    F.update({ix:strip(pf(first_six+ix),units) for ix in cols})
    return strip(pf(first_six),units),F


def secant_word(word):
    gens={'u':[(2,O)],'v':[(0,O),(1,a),(3,H)],'s':[(3,O)],'l':[(0,O),(1,a-q),(2,D)]}
    def pair(w):
        vals=[Z]*12
        for x,xc in gens[w[0]]:
            for y,yc in gens[w[1]]:
                for n,f in enumerate(native.word(x,y)):
                    vals[n]=(vals[n]+xc*yc*f.compose(A,B)*(O if n<6 else I))%mod
        return vals
    v,w=pair(word[:2]),pair(word[2:]);M=phase()[1]
    return sum(((v[n]*w[k]-v[k]*w[n])*M[n][k] for n,k in combinations(range(12),2)),Z)%mod
