"""Monic relative basis, its Hilbert series and central quartics of the special fiber."""
from functools import lru_cache
import sympy as sp
from verify_scalar_minus_ternary_one_square_projection import add,scale

P,Q,a,b,h = sp.symbols('P Q a b h')
c = a*P+b*Q
d = h*(P+Q)
letters = 'puvq'


def swap(value):
    return sp.sympify(value).xreplace({P:Q,Q:P})


def context(left,row,right):
    odd = (left.count('u')+left.count('v')) % 2
    return {left+w+right:swap(v) if odd else v for w,v in row.items()}


def reducer(table):
    @lru_cache(None)
    def word(w):
        for leading,row in table.items():
            i = w.find(leading)
            if i >= 0:
                return normal(context(w[:i],row,w[i+len(leading):]))
        return {w:1}

    def normal(row):
        return add(*(scale(value,word(w)) for w,value in row.items()))
    return normal


def overlaps(table):
    normal = reducer(table)
    for left,row in table.items():
        for right,other in table.items():
            for i in range(1,min(len(left),len(right))):
                if left[-i:] == right[:i]:
                    yield normal(add(context('',row,right[i:]),scale(-1,context(left[:-i],other,''))))


initial = {'pp':{'':P},'qq':{'':Q},'uv':{'':c},'vu':{'':swap(c)},'vv':{'':d,'uu':-1},
           'uq':{'pu':1},'qp':{'pq':1},'qv':{'vp':1}}
extra = {'upq':{'pup':1},'uuu':{'v':-c,'u':d},'vpu':{'q':swap(c)},
         'quu':{'vpv':-1,'q':d},'upvp':{'pupv':1},'uupu':{'pu':d,'vq':-c},
         'qupu':{'vpvq':-1,'':Q*d}}
rules = {**initial,**extra}
centers = [
    ['pquu','pupu','quup','upup'],
    ['pvqu','qupv','upvq','vqup'],
]


def order(w):
    return len(w),tuple(letters.index(i) for i in w)


def basis_check():
    table = dict(initial)
    for left,row in extra.items():
        for residual in overlaps(table):
            if residual.get(left) in (-1,1) and max(residual,key=order)==left:
                pivot = residual.pop(left)
                if not add(residual,scale(pivot,row)):
                    break
        else:
            raise AssertionError(left)
        table[left]=row
    for left,row in table.items():
        assert all(order(w)<order(left) for w in row)
        assert all((w.count('u')+w.count('v')-left.count('u')-left.count('v'))%2==0 for w in row)
        assert all(k not in left for k in table if k!=left)
    assert not any(overlaps(table))
    prefixes = sorted({w[:i] for w in table for i in range(len(w))})
    transition = sp.zeros(len(prefixes))
    for i,prefix in enumerate(prefixes):
        for letter in letters:
            term=prefix+letter
            if not any(term.endswith(k) for k in table):
                state=max((u for u in prefixes if term.endswith(u)),key=len)
                transition[i,prefixes.index(state)] += 1
    t=sp.Symbol('t')
    series=((sp.eye(len(prefixes))-t*transition).inv()*sp.ones(len(prefixes),1))[prefixes.index('')]
    assert sp.cancel(series-(1+t)**2/(1-t)**2)==0


@lru_cache(None)
def basis(n):
    if n<0:
        return []
    if n==0:
        return ['']
    return [w+l for w in basis(n-1) for l in letters if all(not (w+l).endswith(k) for k in rules)]


def quartics_check():
    def at_origin(value):
        return sp.sympify(value).subs({P:0,Q:0})
    fixed = {w:{v:at_origin(e) for v,e in row.items() if at_origin(e)} for w,row in rules.items()}
    normal = reducer(fixed)
    for g in centers:
        for l in letters:
            assert not normal(add({l+w:1 for w in g}, {w+l:-1 for w in g}))
    for degree,expected in enumerate([1,4,8,12,14,12,8,4,1,0]):
        words=basis(degree)
        rows=[normal({w+s:1 for s in g}) for g in centers for w in basis(degree-4)]
        matrix=sp.Matrix([[entry.get(w,0) for w in words] for entry in rows])
        assert len(words)-matrix.rank()==expected


if __name__=='__main__':
    basis_check()
    quartics_check()
    print('PASS relative graph basis, all overlaps, Hilbert series, two central quartics and finite quotient')
