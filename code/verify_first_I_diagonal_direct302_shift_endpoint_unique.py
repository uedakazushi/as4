"""Recover the shifted endpoint trace uniquely, including closed coefficient fibers."""
from functools import reduce
from itertools import combinations

from flint import fmpq_mpoly_ctx, fmpq_poly

from exact_number_field_polynomial import NumberFieldPolynomial
from first_I_direct297_shift_endpoint_rows import ENDPOINT, descend, endpoint_cover, matched_quadric, phase_sources, strip

BASE = fmpq_mpoly_ctx.get(("B","V","X","k"))
B,V,X,k = BASE.gens()
j = 2-k
c,d = k*k-1,j*j-1
qk,qj = c-2*k,d-2*j
N = k*(d*X+B*qj)-V**3*j*(c*X+qk)
C = k*(d*X+B*qj)-V*B*j*(c*X+qk)
GATES = (B,V,X,k,k-1,k+1,k-2,k-3,c+2*k,d+2*j,B-V*V,X+V,X*V+B,X+1,X+B,c*X+qk,d*X+B*qj,N,C)
BN = X*(k*k-3*k)-V*(X*(k*k-k-2)+k-3)
BD = k+1


def swapped_trace_row(q):
    A,B,V,X,k = ENDPOINT.gens()
    terms = q.to_dict()
    max_b = max(a+b+x for a,b,v,x,e in terms)
    max_v = max(v for a,b,v,x,e in terms)
    blocks = {}
    for (a,b,v,x,e),c in terms.items():
        blocks.setdefault(e,{})[a,max_b-a-b-x,max_v-v,x,0] = c
    value = sum((ENDPOINT.from_dict(row)*(2-k)**e for e,row in blocks.items()),ENDPOINT.constant(0))
    return strip(value,(B,V,X,k,k-1,k+1,k-2,k-3))


def base_graph(f):
    """Clear the known denominator of B=BN/BD."""
    groups = {}
    degree = f.degrees()[0]
    for (e,v,x,k),q in f.to_dict().items():
        groups.setdefault(e,{})[(0,v,x,k)] = q
    return sum((BASE.from_dict(row)*BN**e*BD**(degree-e) for e,row in groups.items()),BASE.constant(0))


def distinct_factors(values):
    out = []
    for q in values:
        for f,_ in q.factor()[1]:
            if f not in out:
                out.append(f)
    return out


def cubic_coefficients():
    f = endpoint_cover(matched_quadric(1))
    data = f.to_dict()
    assert {i-j for i,j,_,_,_ in data} == {-2,-1,0,1}
    return [BASE.from_dict({(b,v,x,k):q for (a,b,v,x,k),q in data.items() if a-b == m})
            for m in range(-2,2)]


def x_coeff(q,power):
    return BASE.from_dict({(b,v,0,k):c for (b,v,x,k),c in q.to_dict().items() if x == power})


def pseudo_remainder(f,g):
    degree = g.degrees()[2]
    lead = x_coeff(g,degree)
    while f and f.degrees()[2] >= degree:
        e = f.degrees()[2]
        f = lead*f-X**(e-degree)*x_coeff(f,e)*g
    return f


def gcd(polys):
    return reduce(lambda a,b:a.gcd(b),polys)


def pair_results(rows,index,units):
    return [strip(p.resultant(q,index),units) for p,q in combinations(rows,2)]


def coefficient_field(factor):
    p = fmpq_poly()
    for (b,v,x,e),q in factor.to_dict().items():
        assert (b,v,x) == (0,0,0)
        p[e] = q
    return NumberFieldPolynomial(p/p.leading_coefficient())


def evaluate(q, values, field):
    """Leave one requested variable free over the exact coefficient field."""
    free = values.index(None)
    grouped = {}
    for mon,c in q.to_dict().items():
        reduced = tuple(int(e) for e in mon[:-1])
        poly = grouped.setdefault(reduced,fmpq_poly())
        poly[mon[-1]] = c
    result = [fmpq_poly() for _ in range(max(0,int(q.degrees()[free])+1))]
    powers = {}
    for mon,coef in grouped.items():
        for i,e in enumerate(mon):
            if i == free or not e:
                continue
            if (i,e) not in powers:
                powers[i,e] = values[i]**e % field.q
            coef = (coef*powers[i,e]) % field.q
        result[mon[free]] += coef
    return field.trim([z % field.q for z in result])


def common(values,field):
    return reduce(field.gcd,values,[])


def test_fiber(factor, v_rows, x_rows, gates, original):
    field = coefficient_field(factor)
    zero = fmpq_poly()
    vg = common([evaluate(q,(zero,None,zero),field) for q in v_rows],field)
    assert 1 <= len(vg) <= 2
    if len(vg) == 1 or not vg[0]:
        return False
    v = -vg[0]
    xg = common([evaluate(q,(zero,v,None),field) for q in x_rows],field)
    assert 1 <= len(xg) <= 2
    if len(xg) == 1:
        return False
    x = -xg[0]
    def base_value(q):
        vals = evaluate(q,(None,v,x),field)
        assert len(vals) <= 1
        return vals[0] if vals else zero
    if any(not base_value(q) for q in gates):
        return False
    b = base_value(BN)*field.iv(base_value(BD)) % field.q
    residual = common([evaluate(q,(None,b,v,x),field) for q in original],field)
    assert residual == [fmpq_poly([1])]
    return True


def check():
    odd = descend(endpoint_cover(matched_quadric(1)))[1]
    A0,B0,V0,X0,k0 = ENDPOINT.gens()
    constraint = strip(odd.resultant(swapped_trace_row(odd),0),(X0,B0-V0*V0))
    assert constraint.degrees() == (0,3,6,5,9) and len(constraint) == 549
    coeffs = [strip(q,GATES) for q in cubic_coefficients()]
    assert (k-3)*coeffs[0]+(k+1)*coeffs[3] == N*(BD*B-BN)
    units = distinct_factors([base_graph(q) for q in GATES])
    rows = [strip(base_graph(q),units) for q in coeffs]
    assert rows[0] == rows[3]
    rows = rows[:3]
    resultants = pair_results(rows,2,units)
    shared = gcd(resultants)
    factors = distinct_factors([shared])
    f19, = [f for f in factors if f.degrees()[1] == 3]
    assert len(factors) == 3 and V-1 in factors and qk in factors and len(f19) == 19
    reduced = [strip(q,factors) for q in resultants]
    generic = gcd(pair_results(reduced,1,units))
    p = strip(pseudo_remainder(rows[1],rows[0]),units)
    assert p.degrees()[2] == 1
    lead,constant = x_coeff(p,1),x_coeff(p,0)
    gate = base_graph(B-V*V)
    assert not (x_coeff(gate,0)*lead-x_coeff(gate,1)*constant)%f19
    closed = gcd([strip(f19.resultant(q,1),units) for q in (lead,constant)])
    fixed_units = distinct_factors([q.subs({"V":1}) for q in units])
    fixed_rows = [strip(q.subs({"V":1}),fixed_units) for q in rows]
    fixed = gcd(pair_results(fixed_rows,2,fixed_units))
    original = phase_sources([0])[0]
    seen = []
    for proj,vs,xs,expected in (
            (generic,reduced,rows,[3,3,7,7,28]),
            (closed,[f19,lead,constant],rows,[4,50]),
            (fixed,[V-1],fixed_rows,[4])):
        polys = distinct_factors([strip(proj,units+[qk])])
        assert sorted(f.degrees()[3] for f in polys) == expected
        for f in polys:
            if test_fiber(f,vs,xs,units,original):
                seen.append(f.degrees()[3])
    assert sorted(seen) == [7,7,28]
    print("PASS unique shifted trace on every endpoint chart; native Q0 excludes the three degree-7,7,28 residue fields")


if __name__ == "__main__":
    check()
