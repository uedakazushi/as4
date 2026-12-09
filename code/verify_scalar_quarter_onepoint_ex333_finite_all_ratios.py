"""True second base points on the two generic phase branches of the normalized ratio chart."""
import sympy as sp
from sympy import I, QQ_I
from sympy.polys.rings import ring

from scalar_quarter_onepoint_ex332_full_ratio_chart import equations,g,h
from verify_scalar_quarter_onepoint_finite_ratios import t,field


PIVOTS = [('0022',h('20')),('0212',h('12')),('0222',h('22')),('0122',h('21')),
          ('0002',h('00')),('0112',h('11')),('0012',h('01')),('0021',h('10')),
          ('1222',g('121')),('0221',g('110')),('0121',g('010')),('0111',g('000')),
          ('1112',g('020')),('1122',g('111')),('0211',g('100'))]


def chart(scale):
    data,forms = equations(t)
    names = [g(w) for w in ('000','010','020','100','101','110','111','121')]
    names += [h(w) for w in ('00','01','10','11','12','20','21','22')]
    names += list(sp.symbols('a b c d x'))
    polynomials,*gens = ring([str(v) for v in names],field)
    mapping = dict(zip(names,gens))
    normalization = dict(zip([g(w) for w in ('002','012','102','112','120')],(0,0,0,1,scale)))

    def convert(p):
        return polynomials.from_dict({m:field.from_sympy(c) for m,c in sp.Poly(p.subs(normalization),*names).terms()})

    rows = {m:convert(q) for m,q in data.items()}
    forms = [convert(q) for q in forms]
    for word,variable in PIVOTS:
        v = mapping[variable]
        coefficient = rows[word].coeff(v)
        assert coefficient and rows[word].diff(v)==polynomials.ground_new(coefficient)
        value = -(rows[word]-coefficient*v)*polynomials.ground_new(field.one/coefficient)
        rows = {w:p.compose(v,value) for w,p in rows.items()}
        forms = [p.compose(v,value) for p in forms]
    equation = rows['0102']
    assert all(not p.rem(equation) for p in rows.values())
    return polynomials,gens[-5:],mapping[g('101')],equation,forms


def test():
    r,(a,b,c,d,x),z,equation,forms = chart(0)
    assert equation==equation.coeff(z*z)*z*z
    assert all(not q.compose([(a,r.zero),(b,r.one),(c,r.zero),(d,r.zero),(z,r.zero)]) for q in forms)

    r,(a,b,c,d,x),z,equation,forms = chart(1)
    scalar,linear,quadratic = [equation.coeff(z**degree) for degree in range(3)]
    assert equation==quadratic*z*z+linear*z+scalar
    discr = linear*linear-4*quadratic*scalar
    def square(poly):
        unit,factors = poly.sqf_list()
        root = poly.ring.one
        for p,exponent in factors:
            assert not exponent%2
            root *= p**(exponent//2)
        return unit,root
    n,p = square(discr.numer)
    m,q = square(discr.denom)
    assert n/m==QQ_I.from_sympy(sp.Rational(1,16))
    root = field.dtype(p,q)/4
    assert root*root==discr
    t0 = r.ground_new(field.gens[0])
    i0 = r.ground_new(field.from_sympy(I))
    target,*_ = ring('x',field)
    for sign in (-1,1):
        value = (-linear+sign*root)/(2*quadratic)
        normalization = [(z,r.ground_new(value)),(a,r.zero),(b,x*x),(c,(1+t0)*x),(d,-1-t0)]
        q0,q1,j,lb,lc,hf = [p.compose(normalization) for p in forms]
        assert not j
        five = [q0,q1,x*x*lb+(1+t0)*x*lc,x*x*hf+(t0-i0)*(1+t0)*lc,x*hf-(t0-i0)*lb]
        gcd = target.zero
        for row in five:
            assert all(sum(deg)==deg[-1] for deg in row)
            gcd = gcd.gcd(target.from_dict({(m[-1],):coef for m,coef in row.items()}))
        assert gcd.degree()==2 and gcd.coeff(1)!=0
    print('PASS. Two generic ratio branches each give two genuine second base points counted with multiplicity.')


if __name__=='__main__':
    test()
