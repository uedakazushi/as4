"""Exclude the whole rank-three finite transverse one-sided B2s phase graph."""
from functools import cache
from itertools import combinations,product

import sympy as sp

from scalar_quarter_b2s_ex338_one_sided import (
    A,I,O,V,Z,a,affine,at,borders,center,contains,determinant,direction,e,ev,gates,
    j,line_points,linear_rows,mod,q,quotient,relation,secant_word,strip,unit,
)


def abstract_border():
    rho=(sp.I-1)/2
    raw={}
    for letters in product('uvsl',repeat=4):
        start=''.join(letters)
        if start in raw:continue
        factors={start:sp.Integer(1)};todo=[start];zero=False
        while todo:
            s=todo.pop()
            zero|=any(x in s for x in ('vu','uu','ss'))
            moves=[(s[1:]+s[0],sp.I)]
            for k in range(3):
                pair=s[k:k+2]
                if pair in ('sl','ls'):
                    moves.append((s[:k]+pair[::-1]+s[k+2:],1/rho if pair=='sl' else rho))
            for t,v in moves:
                value=sp.expand_complex(factors[s]*v).expand()
                if t in factors:zero|=factors[t]!=value
                else:factors[t]=value;todo.append(t)
        x=0 if zero else sp.Symbol(start)
        raw.update({s:c*x for s,c in factors.items()})
    @cache
    def pf(S):
        if not S:return 1
        return sum((-1)**(k+1)*raw[S[0]+S[k]]*pf(S[1:k]+S[k+1:]) for k in range(1,len(S)))
    p=pf(('us','ul','su','sv','uv','sl','vs','lu'))
    g=raw['uvvs']*raw['usll']-raw['uvsl']**2
    assert sp.expand(p+raw['usul']*raw['usvs']*g)==0


def rank_boundaries():
    rows=linear_rows();origin=center(q)
    assert all(not (sum((v*x for v,x in zip(r,origin)),Z)+r[-1])%mod for r in rows)
    vec=direction()
    assert all(not sum((v*x for v,x in zip(r,vec)),Z)%mod for r in rows)
    contains(vec,q-2,gates+(j,))
    contains(vec,2*e+(I-1)*(j+1),gates+(j,))
    assert all(not at(at(f,3,2*O),6,(1-I)*(j+1)/2) for f in vec)
    g=(1-I)*q-4*e
    at_zero=[at(f,7,Z) for f in vec]
    assert any(at_zero) and all(not f or unit(quotient(f,g),[]) for f in at_zero)


def eliminated_line():
    pts=line_points()
    p,fs=borders(pts,gates+(j,))
    assert not at(p,0,Z)
    # j=0 is checked before cancelling any factor of j.
    points0=[at(f,7,Z) for f in pts]
    p0,_=borders(points0,(q,e))
    assert not p0
    sources=[fs[12],fs[18],fs[9,11],fs[10,11],p]
    table=[affine(strip(f,[A]),(A,a)) for f in sources]
    coefficient=relation([table[n] for n in (0,2,3,4)])
    assert unit(quotient(coefficient,j+2+I),[])
    value=-2-I
    table=[[at(f,7,value) for f in row] for row in table]

    # On this remaining value, vu=0 and sl=((i-1)/2)ls. Cyclic expansion of
    # Pf(us,ul,su,sv,uv,sl,vs,lu) gives the product used below.
    def w(word):return at(ev(secant_word(word),pts),7,value)
    assert unit(w('usul'),[q,e]) and unit(w('usvs'),[q,e])
    g=strip((w('uvvs')*w('usll')-w('uvsl')**2)%mod,[q,e,A])
    assert g and g.degrees()[0]==0 and g.degrees()[2]==0
    for ix in combinations(range(5),3):
        assert quotient(determinant([table[n] for n in ix]),g) is not None
    minors=[determinant([[table[n][c] for c in cols] for n in ix])
            for ix in combinations(range(4),2) for cols in combinations(range(3),2)]
    contains([g]+minors,O,[e,q,q-2])

    # q=2 with a nonzero line vector. Both residual rows are multiples of A.
    closed=[at(f,3,2*O) for f in sources[:2]]
    closed=[strip(at(f,7,value),[A,e,2*e-(1-I)*(value+1)]) for f in closed]
    contains(closed,O,[])


if __name__=='__main__':
    abstract_border()
    rank_boundaries()
    eliminated_line()
    print('PASS. Every nonzero transverse cofactor on the k=i line is excluded.')
