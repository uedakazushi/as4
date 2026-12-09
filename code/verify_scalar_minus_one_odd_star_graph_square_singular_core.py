"""Relative basis and Tor degree bounds for the singular complementary form."""
from functools import lru_cache

import sympy as sp
from verify_scalar_minus_ternary_secant_square_core import add,scale,reducer,ambiguities
from verify_scalar_minus_one_odd_star_horizontal_complete import native,x,y,z,m,n,o
from exact_multivariate_hilbert import FractionField,hilbert

lam,C=sp.symbols('lam C')
letters='tzxy'
initial={'yx':{'xy':1,'xt':1,'tx':-1}, 'yt':{'ty':-1},
         'xt':{'tx':1,'tz':-1,'zt':-1}, 'yz':{'zy':1,'tx':-1,'xt':-1},
         'xx':{'zx':1,'xz':-1,'tt':-lam}, 'yy':{'':-C,'tt':-1}, 'zz':{'':C}}
extra={'ztx':{'ztz':1,'t':C,'txz':-1}, 'xzx':{'ztt':-lam,'ttz':-lam,'tzt':-lam},
       'zttt':{'tz':-C/lam,'zt':-C/lam,'tttz':-1,'ttzt':-1,'tztt':-1},
       'ztzt':{'zttz':-sp.S.Half,'tt':-C/2,'zttx':sp.S.Half,'txzt':sp.S.Half},
       'xztt':{'tt':C,'zttz':1,'zttx':1,'zx':C/lam,'xz':-C/lam,
               'ttzx':1,'ttxz':-1,'tztz':2}}
rules={**initial,**extra}


def relations(parameter):
    return [{'xy':1,'yx':-1,'xt':1,'tx':-1}, {'ty':1,'yt':1},
            {'tz':1,'zt':1,'xt':1,'tx':-1}, {'yz':1,'zy':-1,'tx':1,'xt':1},
            {'zx':1,'xz':-1,'xx':-1,'tt':-parameter}, {'yy':1,'zz':1,'tt':1}]


def curvature_check():
    v,j=sp.symbols('v j',nonzero=True)
    Q=x*x.T
    S=y*y.T+z*z.T
    V=(v*y).row_join(sp.zeros(3,1))
    k=1/(o**2*v**2)
    A=-Q/o+o*k*S
    cur,image=native(Q,S,V,A,k,j)
    subs={m:0,n:0}
    assert cur[:3,:3].subs(subs)==-o*Q
    assert cur[:3,3:]==-v*z*x.T
    assert (cur[3:,3:].subs(subs)+Q/o).applyfunc(sp.cancel).is_zero_matrix
    # Original x,y,z,t as columns in the normalized X,Y,Z,T basis.
    T=sp.diag(1/v,1,1,o*v)
    image=sp.kronecker_product(T,T)*image.subs(subs)
    rows=relations(j*o**2*v**4)
    words=[c+d for c in 'xyzt' for d in 'xyzt']
    target=sp.Matrix([[r.get(w,0) for r in rows] for w in words])
    pivots=[words.index(w) for w in ('xy','ty','zt','yz','zx','yy')]
    assert (image-target*target[pivots,:].inv()*image[pivots,:]).applyfunc(sp.cancel).is_zero_matrix


def word_order(w):
    return len(w),tuple(letters.index(c) for c in w)


def basis_check():
    table=dict(initial)
    for left,row in extra.items():
        normal=reducer(table)
        for ambiguity in ambiguities(table):
            diff=normal(ambiguity)
            if diff and max(diff,key=word_order)==left:
                pivot=diff.pop(left)
                if pivot in (2,-2,lam,-lam) and not add(diff,scale(pivot,row)):
                    break
        else:
            raise AssertionError(left)
        table[left]=row
    for left,row in table.items():
        assert all(word_order(w)<word_order(left) for w in row)
        assert all(v not in left for v in table if v!=left)
    normal=reducer(table)
    assert not any(normal(amb) for amb in ambiguities(table))
    prefixes=sorted({w[:i] for w in table for i in range(len(w))})
    M=sp.zeros(len(prefixes))
    for i,w in enumerate(prefixes):
        for c in letters:
            term=w+c
            if not any(term.endswith(k) for k in table):
                state=max((s for s in prefixes if term.endswith(s)),key=len)
                M[i,prefixes.index(state)]+=1
    s=sp.Symbol('s')
    H=((sp.eye(len(prefixes))-s*M).inv()*sp.ones(len(prefixes),1))[prefixes.index('')]
    assert sp.cancel(H-(1-s*s)/(1-s)**4)==0


def tor_bounds():
    tips=set(rules)|{c+'C' for c in letters}
    chains={(c,1) for c in letters}|{('C',2)}
    bounds=[]
    for i in range(1,6):
        bounds.append(max(degree for _,degree in chains))
        following=set()
        for w,degree in chains:
            candidates={t[k:] for t in tips for k in range(1,min(len(w),len(t)-1)+1)
                        if w.endswith(t[:k]) and not any(u in t[k:] for u in tips)}
            for b in candidates:
                if not any(b.startswith(other) for other in candidates if other!=b):
                    following.add((b,degree+len(b)+b.count('C')))
        chains=following
    assert bounds==[2,4,6,8,10]


@lru_cache(None)
def basis(degree):
    if degree<0:
        return []
    if not degree:
        return ['']
    return [w+c for w in basis(degree-1) for c in letters if all(not (w+c).endswith(t) for t in rules)]


if __name__=='__main__':
    curvature_check()
    basis_check()
    tor_bounds()
    field=FractionField([lam])
    rows=[[('xyzt'.index(w[0]),'xyzt'.index(w[1]),field(a)) for w,a in r.items() if a]
          for r in relations(0)]
    assert hilbert(rows,field,5)[0]==[1,4,10,20,35,59]
    print('PASS native singular square chart, all monic overlaps, Tor bounds and zero boundary')
