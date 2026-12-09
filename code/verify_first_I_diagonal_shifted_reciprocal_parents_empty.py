"""Exclude all reciprocal parents Aa=1 on j=2-k, including the closed trace fibers."""
from collections import defaultdict
from functools import cache, reduce

from flint import fmpq_poly

from exact_number_field_polynomial import NumberFieldPolynomial
from verify_first_I_unrestricted_reciprocal_ratio_finite import (
    RING, r, t, k, D, zero, one, chart, fraction, restrict, reduce_open,
    original_data, projected_forms, joint_chart, pullback, trace_rows, value_at_trace,
)

# After the two involutions the same four slots are x=r+1/r, T=t/z,
# K=z^2 and w=(D-1)/(z(D+1)), where z=k_old-1.
x,T,K,w = r,t,k,D


def source():
    coords,units,_ = chart(2-k,one)
    nn,nd,sn,sd,ln,ld = coords
    rn,rd = fraction(ln-(1+r)*ld,ld)
    cn,cd = fraction(sn*(rn+(r+1)*t*rd),sd*r*rd)
    args = [(nn,nd),(rn,rd),(cn,cd),(sn,sd),(r,one),
            (sn,sd*r*r),(k,one),(2-k,one),(r*D,one)]
    joint = reduce_open(pullback(joint_chart(projected_forms()[1]),args),units)
    rows,_ = original_data()
    b0,a0 = restrict(rows[10],coords)
    assert reduce_open(a0,units) == one
    native = []
    for i in (1,2):
        b,a = restrict(rows[i],coords)
        native.append(reduce_open(a0*b-b0*a,units))
    return units,joint,native


@cache
def scale_power(i,degree):
    return (1+w*k)**i*(1-w*k)**(degree-i)


def mark_parts(p):
    """Split at z and -z after clearing the uniform power of 1-wz."""
    groups = defaultdict(dict)
    for (rr,tt,kk,dd),co in p.to_dict().items():
        groups[kk,dd][rr,tt,tt,0] = co
    degree = p.degrees()[3]
    value = sum((RING.from_dict(c)*(k+1)**ki*scale_power(di,degree)
                 for (ki,di),c in groups.items()),zero)
    return [RING.from_dict({(rr,tt,kk//2,dd):co for (rr,tt,kk,dd),co in value.to_dict().items()
                            if kk%2 == parity}) for parity in (0,1)]


def components(p):
    gates = [x-2,x+2,w,K,K-1,K-2,K-4,K*K-12*K+4,K*w*w-1]
    return [reduce_open(q,gates) for part in trace_rows(p) if part for q in mark_parts(part) if q]


def add_factors(gates,p):
    assert p
    for f,_ in p.factor()[1]:
        if f not in gates:
            gates.append(f)


def mark_norm(p):
    first,second = mark_parts(p)
    return first**2-K*second**2


def base_units(units):
    out = []
    for gate in units:
        if gate.degrees()[:2] == (0,0):
            add_factors(out,mark_norm(gate))
    for gate in (w,K-2):
        if gate not in out:
            out.append(gate)
    return out


def trace_and_units(units,joint):
    a,b = components(joint)
    assert a.degrees()[:2] == b.degrees()[:2] == (1,1)
    ap,bp = a.derivative(1),b.derivative(1)
    ac,bc = a.subs({"t":0}),b.subs({"t":0})
    base = base_units(units)
    assert reduce_open(bc,base+[x-2,x+2]) == one
    trace = reduce_open(ap*bc-bp*ac,base+[x-2,x+2])
    assert trace.degrees()[0] == 1
    den,num = trace.derivative(0),-trace.subs({"r":0})
    x_units = [x-2,x+2,bp]
    for gate in units:
        degree = gate.degrees()[0]
        if degree <= 0 or gate.degrees()[1] > 0 or gate == r:
            continue
        reverse = RING.from_dict({(degree-i,j,e,v):co for (i,j,e,v),co in gate.to_dict().items()})
        even,odd = trace_rows(reduce_open(gate*reverse,[r]))
        assert not odd
        add_factors(x_units,mark_norm(even))
    return base,x_units,bp,bc,num,den


def substitute_t(native,bp,bc):
    equations = []
    for p in native:
        for q in components(p):
            assert q.degrees()[1] == 1
            equations.append(q.subs({"t":0})*bp-q.derivative(1)*bc)
    return equations


def specialize_field(poly):
    data = poly.to_dict()
    assert poly.degrees() == (0,0,poly.degrees()[2],0)
    p = fmpq_poly([data.get((0,0,i,0),0) for i in range(poly.degrees()[2]+1)])
    return NumberFieldPolynomial(p/p.leading_coefficient())


def polynomial_w(p,field):
    assert p.degrees()[:2] == (0,0)
    data = p.to_dict()
    return field.trim([fmpq_poly([data.get((0,0,kk,j),0) for kk in range(p.degrees()[2]+1)]) % field.q
                       for j in range(p.degrees()[3]+1)])


def polynomial_x(p,field,ww):
    powers = [fmpq_poly([1])]
    for _ in range(p.degrees()[3]):
        powers.append(powers[-1]*ww % field.q)
    groups = {}
    for (i,j,e,v),co in p.to_dict().items():
        assert not j
        groups.setdefault((i,v),[0]*(p.degrees()[2]+1))[e] = co
    out = [fmpq_poly([]) for _ in range(p.degrees()[0]+1)]
    for (i,v),co in groups.items():
        out[i] += fmpq_poly(co)*powers[v] % field.q
    return field.trim([f % field.q for f in out])


def check_closed(base,bp,num,den,equations):
    flat = reduce_open(den,base)
    projection = reduce_open(flat.resultant(num,3),base)
    factors = [q for q,_ in projection.factor()[1]]
    assert sorted(q.degrees()[2] for q in factors) == [1,2,3,4]
    remaining = []
    for h in factors:
        field = specialize_field(h)
        common = field.gcd(polynomial_w(flat,field),polynomial_w(num,field))
        for gate in base:
            common = field.sat(common,polynomial_w(gate,field))
        assert 1 <= len(common) <= 2
        if len(common) == 1:
            continue
        remaining.append(field.q.degree())
        ww = -common[0]  # monic linear
        trace = reduce(field.gcd,[polynomial_x(p,field,ww) for p in equations[:4]])
        assert len(trace) == 2
        for gate in (x-2,x+2,bp):
            trace = field.sat(trace,polynomial_x(gate,field,ww))
        assert len(trace) == 1
    assert sorted(remaining) == [3,4]


def check_open(base,x_units,num,den,equations):
    units = base[:]
    add_factors(units,den)
    for gate in x_units:
        add_factors(units,reduce_open(value_at_trace(gate,num,den),units))
    polynomials = []
    for equation in equations:
        equation = reduce_open(equation,base+x_units)
        polynomials.append(reduce_open(value_at_trace(equation,num,den),units))
    # Each determinant supports every common finite root, including when a leading coefficient drops.
    eliminants = [polynomials[2].resultant(polynomials[i],3) for i in (3,0,6)]
    common = reduce(lambda p,q:p.gcd(q),eliminants)
    residual = reduce_open(common,[K,K-1,K-2,K-4])
    factors = [q for q,_ in residual.factor()[1]]
    assert sorted(q.degrees()[2] for q in factors) == [1,3,3,4,8]
    for h in factors:
        field = specialize_field(h)
        roots = reduce(field.gcd,[polynomial_w(p,field) for p in polynomials])
        assert roots
        for q in units:
            roots = field.sat(roots,polynomial_w(q,field))
        assert len(roots) == 1


def main():
    units,joint,native = source()
    base,x_units,bp,bc,num,den = trace_and_units(units,joint)
    equations = substitute_t(native,bp,bc)
    assert len(equations) == 8
    check_closed(base,bp,num,den,equations)
    check_open(base,x_units,num,den,equations)
    print("PASS shifted reciprocal parents empty: five open projection factors and both closed trace orbits")


if __name__ == "__main__":
    main()
