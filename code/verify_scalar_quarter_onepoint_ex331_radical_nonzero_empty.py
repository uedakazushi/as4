"""Second original base points on each normalized nonzero-radical-cubic chart."""
from itertools import product
import sympy as sp

from verify_scalar_quarter_onepoint_radical_cubic import g,h,source,words


I = sp.I
a,b,c,d,t = sp.symbols('a b c d t')
A,B,C,D,E,F,H = [g(v) for v in ('000','010','100','101','110','111','120')]


def full_source(kind):
    g0 = {w:g(w) for w in words(3)}
    g0['222'] = 1
    for x in '01':
        g0[x+'22']=g0['2'+x+'2']=g0['22'+x]=0
        for y in '01':
            g0['2'+x+y] = g0[x+y+'2']
    for w in ('001','011','021'):
        g0[w]=0
    wt = {'zero':[0,0,0,0], 'symmetric':[1,0,0,0], 'transverse':[0,1,0,0]}[kind]
    for (x,y),v in zip(product('01',repeat=2),wt):
        g0[x+y+'2']=g0['2'+x+y]=v
    def value(entries):
        coords = (b,c,d)
        return sp.expand(sum(coords[int(x)]*coords[int(y)]*entries(x+y) for x,y in product('012',repeat=2)))
    eqs,canonical = source(kind)
    left = [value(lambda word:g0[z+word]) for z in '012']
    right = [value(lambda word:g0[word+z]) for z in '012']
    assert all(sp.expand(q-x-y)==0 for q,x,y in zip(canonical,left,right))
    hf = value(lambda w:h(w) if w!='22' else 0)
    eqs = list(eqs.values())
    quadrics = canonical+[a*c+left[0],-a*b+left[1],hf-(1-I)*a*d]
    unknown = [h(w) for w in words(2) if w!='22']+[g(w) for w in ('020','120','121')]
    units = (1,-1,I,-I,2,-2,2*I,-2*I)
    while True:
        candidate = next(((q,v) for q in eqs for v in unknown if q.coeff(v) in units
                          and not (q-q.coeff(v)*v).has(v)),None)
        if candidate is None:
            break
        q,v = candidate
        replacement = sp.expand(v-q/q.coeff(v))
        eqs = [sp.expand(f.subs(v,replacement)) for f in eqs]
        quadrics = [sp.expand(f.subs(v,replacement)) for f in quadrics]
    return [q for q in eqs if q],quadrics


def ideal(eqs):
    return sp.groebner(eqs,*sorted(set().union(*(q.free_symbols for q in eqs)),key=str),order='grevlex',domain=sp.QQ_I)


def check():
    eqs,quad = full_source('zero')
    gb = ideal(eqs)
    for p in (A*E-B*C,A*F-B*D,C*F-D*E):
        assert gb.reduce(p)[1]==0
    u,v,l,m,n = sp.symbols('u v l m n')
    rank_one = {A:u*l,B:v*l,C:u*m,E:v*m,D:u*n,F:v*n}
    assert all(sp.expand(q.subs(rank_one).subs({a:0,b:v,c:-u,d:0}))==0 for q in quad)

    eqs,quad = full_source('symmetric')
    gb = ideal(eqs)
    assert all(gb.reduce(q.subs({a:0,b:0,c:1,d:0}))[1]==0 for q in quad)

    eqs,quad = full_source('transverse')
    gb = ideal(eqs)
    assert gb.reduce(A*F-B*D)[1]==0
    for p,q in ((A,B),(D,F)):
        phi = p*E-q*C
        assert gb.reduce(p*(H+I)+I*C*phi)[1]==0
        assert gb.reduce(q*(H-I)+I*E*phi)[1]==0
    first = {A:0,D:0,C:0,H:I,a:0,b:1,c:0,d:0}
    second = {B:0,F:0,E:0,H:-I,a:0,b:0,c:1,d:0}
    for values in (first,second):
        assert all(sp.expand(q.subs(values))==0 for q in quad)
    values = {C:(H+I)/(2*t),E:-t*(H-I),B:-2*t*t*A,F:-2*t*t*D,
              a:(1-I)*t,b:-2*I*t*t,c:-1,d:(I-1)*t}
    assert all(sp.expand(q.subs(values))==0 for q in quad)
    homogeneous = [sp.expand(q.subs({A:0,B:0,D:0,F:0,a:-d})) for q in quad]
    # Direct combinations keep the test valid also on specialised C,E,H.
    conic = b*c+d*d
    line = C*b+E*c+(H+1)*d
    assert homogeneous==list(map(sp.expand,[c*line,b*line,2*conic,0,b*line,(1-I)*(d*line-H*conic)]))


if __name__=='__main__':
    check()
    print('PASS. All three nonzero radical-cubic charts have an additional original projective base point.')
