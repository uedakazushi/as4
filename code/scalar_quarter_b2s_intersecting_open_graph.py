"""Global finite chart for a common parent with horizontal part x+h*y, h nonzero."""
from functools import cache

import sympy as sp
from sympy.polys.fields import field
from sympy.polys.rings import ring

from scalar_quarter_b2s_intersecting_words import A, B, c, e, h, l, parent_data, phases, r

PIVOTS = ((4,"wxz"),(5,"wwy"),(7,"zyz"),(6,"wzy"),(8,"zyw"),(10,"wxy"),(11,"wxx"))


@cache
def graph():
    K, rr, ee = field("r,e",sp.QQ_I)
    unit_factors = (rr*(rr**4-1)*ee).numer
    def is_unit(p):
        while not p.is_ground:
            g = p.gcd(unit_factors)
            if g.is_ground:
                return False
            p = p.exquo(g)
        return bool(p)
    def unit(f):
        assert f and is_unit(f.numer) and is_unit(f.denom)
        return f

    t = sp.Symbol("t")
    D, hh, ll, cc, aa, bb, tt, *vv = ring((h,l,c,A,B,t,*phases[4:]),K)
    native, words = parent_data("x")
    # Triple-nil evaluations with the common horizontal component vanish.
    native["phase"] = phases[4]+h**2*words["yyzw"]-t
    rows = {k:D.from_expr(f) for k,f in native.items()}
    for n,key in PIVOTS:
        x = vv[n-4]
        coeff = rows[key].diff(x)
        assert coeff.is_ground
        value = x - rows[key].quo_ground(unit(coeff.LC))
        rows = {k:f.compose(x,value) for k,f in rows.items()}
    rows["zwx"] = rows["zwx"].exquo(hh)
    variables = (bb,ll,cc,aa)
    names = ("zwx","zwy","zxw","phase")
    matrix = [[rows[k].diff(a) for a in variables] for k in names]
    rhs = [-rows[k].compose([(a,D.zero) for a in variables]) for k in names]
    def det(m):
        if len(m)==1:
            return m[0][0]
        return sum(((-1)**j*f*det([line[:j]+line[j+1:] for line in m[1:]])
                    for j,f in enumerate(m[0]) if f),D.zero)
    d = det(matrix)
    assert d.is_ground
    denominator = unit(d.LC)
    replacements = []
    for j,x in enumerate(variables):
        m = [line[:j]+[b]+line[j+1:] for line,b in zip(matrix,rhs)]
        replacements.append((x,det(m).quo_ground(denominator)))
    centers=(3*hh**2+1,hh**2+hh,-hh**2+hh,2*hh**3-2*hh)
    assert all(f.compose(tt,D.zero)==z for (_,f),z in zip(replacements,centers))
    assert all(not rows[k].compose(replacements) for k in names)
    reduced = [rows[k].compose(replacements).exquo(tt) for k in ("zxx","zxy")]
    def linear_row(f):
        a, b, c0 = f.diff(hh), f.diff(tt), f.compose([(hh,D.zero),(tt,D.zero)])
        assert all(vv0.is_ground for vv0 in (a,b,c0))
        assert f==hh*a+tt*b+c0
        return a.LC,b.LC,c0.LC
    (a1,b1,c1),(a2,b2,c2) = map(linear_row,reduced)
    determinant = a1*b2-a2*b1
    t_numerator = unit(a2*c1-a1*c2)
    assert determinant
    # At a solution determinant*t is a unit, hence the following inversion is valid on every fiber.
    hval,tval = (b1*c2-b2*c1)/determinant,t_numerator/determinant
    valuation = [(hh,D.ground_new(hval)),(tt,D.ground_new(tval))]
    parameters = {r:rr,e:ee,h:hval,t:tval}
    for (x,f),symbol in zip(replacements,(B,l,c,A)):
        value = f.compose(valuation)
        assert value.is_ground
        parameters[symbol] = value.LC
    return K, parameters
