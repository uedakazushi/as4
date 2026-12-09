"""Normal words, Tor bounds and a regular point for the singular-pairing transverse chart."""
from functools import lru_cache

import sympy as sp
from flint import fmpq
from verify_scalar_minus_ternary_secant_square_core import ambiguities,reducer
from sympy.polys.domains import QQ
from sympy.polys.fields import field

from verify_scalar_minus_one_odd_star_graph_rank_two_transverse import radical
from verify_scalar_minus_one_odd_star_graph_square_transverse_basis import reductions,accumulate
from verify_scalar_minus_one_odd_star_graph_square_transverse_regular import ranks_on_normal_basis

ring,c,d,k = field('c,d,k',QQ)
alphabet = 'tyxz'


def word_order(word):
    return len(word),tuple(alphabet.index(a) for a in word)


def complete():
    # With all expressions homogeneous in the weights, the power of the
    # central quadratic is recovered from the length of each reduced word.
    rows = radical(c,d,k)+[{'yy':1,'tt':1,'':-1}]
    tab = {}
    for row,tip,pivot in zip(rows,['zy','zt','yt','xy','xx','zz','yy'],[-1,-1,1,1,1,-1,1]):
        normal,_ = reductions(tab,one=ring.one)
        reduced = {}
        for word,coeff in row.items():
            accumulate(reduced,normal(word),coeff)
        assert max(reduced,key=word_order)==tip and reduced.pop(tip)==pivot
        tab[tip] = {w:-value/pivot for w,value in reduced.items()}
    for tip,desc,pivot in [
        ('xty',('zy','yt',1),1), ('xtz',('xx','xy',1),2), ('zxz',('zz','zz',1),2),
        ('xtxt',('xx','xty',1),-4), ('xtty',('xx','xtz',1),c*c/2),
        ('zxtt',('zz','zxz',1),k-d-2*c*c), ('xttt',('xtz','zz',1),k-d-2*c*c)]:
        _,overlaps = reductions(tab,one=ring.one)
        row = next(row for desc0,row in overlaps() if desc0==desc)
        assert max(row,key=word_order)==tip and row.pop(tip)==pivot
        tab[tip] = {w:-value/pivot for w,value in row.items()}
    assert all(not any(other in tip for other in tab if other!=tip) for tip in tab)
    _,overlaps = reductions(tab,one=ring.one)
    assert not any(row for _,row in overlaps())
    return tab


def series_and_bounds(table):
    prefixes = sorted({w[:i] for w in table for i in range(len(w))})
    mat = sp.zeros(len(prefixes))
    for i,w in enumerate(prefixes):
        for a in alphabet:
            if any((w+a).endswith(tip) for tip in table):
                continue
            dst = max((v for v in prefixes if (w+a).endswith(v)),key=len)
            mat[i,prefixes.index(dst)] += 1
    t = sp.Symbol('t')
    series = ((sp.eye(len(prefixes))-t*mat).inv()*sp.ones(len(prefixes),1))[prefixes.index('')]
    assert sp.cancel(series-(1-t*t)/(1-t)**4)==0
    tips = set(table)|{a+'C' for a in alphabet}
    chains = {(a,1) for a in alphabet}|{('C',2)}
    bounds = []
    for _ in range(5):
        bounds.append(max(degree for _,degree in chains))
        following = set()
        for word,degree in chains:
            options = {v[i:] for v in tips for i in range(1,min(len(word),len(v)-1)+1)
                       if word.endswith(v[:i]) and not any(tip in v[i:] for tip in tips)}
            for tail in options:
                if not any(tail.startswith(other) for other in options if tail!=other):
                    following.add((tail,degree+len(tail)+tail.count('C')))
        chains = following
    assert bounds==[2,4,6,8,10]


def test_point(table):
    a,b,e = sp.Integer(2),sp.Integer(3),sp.S.One
    subst = {c.as_expr():a,d.as_expr():b,k.as_expr():e}
    rhs = {tip:{w:fmpq(str(value.as_expr().subs(subst))) for w,value in row.items()} for tip,row in table.items()}

    @lru_cache(None)
    def words(degree):
        if not degree:
            return ['']
        return [w+letter for w in words(degree-1) for letter in alphabet
                if not any((w+letter).endswith(tip) for tip in table)]

    def basis(degree):
        return [(j,w) for j in range(degree//2+1) for w in words(degree-2*j)]

    relations = radical(a,b,e)
    cols = [[(index,w[0],fmpq(str(coef))) for index,row in enumerate(relations)
             for w,coef in row.items() if coef and w[1]==last] for last in 'xyzt']
    assert ranks_on_normal_basis(cols,rhs,basis)==[4,15,36,70,120,189,280,396]


def pbw():
    letters='typq'
    tips=['yt','py','pt','qy','qt','qp']
    words=[a+b for a in letters for b in letters]
    forms={'x':{'p':1,'q':1},'z':{'p':sp.I,'q':-sp.I},'y':{'y':1},'t':{'t':1}}
    rows=[]
    for row in radical(*sp.symbols('a b e'),sign=1):
        out={}
        for w,b in row.items():
            for a,i in forms[w[0]].items():
                for v,j in forms[w[1]].items():out[a+v]=out.get(a+v,0)+b*i*j
        rows.append([out.get(w,0) for w in words])
    mat=sp.Matrix(rows)
    pivot=mat[:,[words.index(w) for w in tips]]
    assert sp.expand(pivot.det())==-16-16*sp.I
    R=(pivot.inv()*mat).applyfunc(sp.simplify)
    tab={l:{w:-R[i,j] for j,w in enumerate(words) if w not in tips and R[i,j]!=0} for i,l in enumerate(tips)}
    def key(w):return sum(a in 'pq' for a in w),tuple(letters.index(a) for a in w)
    assert all(all(key(w)<key(t) for w in row) for t,row in tab.items())
    normal=reducer(tab)
    assert not any(normal(row) for row in ambiguities(tab))


if __name__=='__main__':
    pbw()
    tab = complete()
    series_and_bounds(tab)
    test_point(tab)
    print('PASS fourteen normal rules, Hilbert series, Tor bounds and eight ranks at (2,3,1)')
