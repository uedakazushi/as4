"""Bound every marked reciprocal-parent incidence by one dimension."""
from itertools import combinations

from flint import fmpq_mpoly_ctx
from sympy import Poly, Rational, Symbol, rem, sqrt

from verify_first_I_diagonal_direct290_global_phase_graph import original_data
from verify_first_I_unrestricted_reciprocal_scales_empty import fraction,open_factors,reduce_open

RING = fmpq_mpoly_ctx.get(("r","t","k","D"))
r,t,k,D = RING.gens()
one,zero = RING.constant(1),RING.constant(0)


def chart(j, bj):
    trace_den = j*(k*k-1)*bj*D**3+k*(j*j-bj*bj)
    trace_num = k*(j*j-2*bj*j-bj*bj)*D+j*bj*(k*k-2*k-1)*D*D
    h,c = fraction(trace_num,trace_den)

    def ratio(a,b,dn,dd):
        z,K = 2*a*b,a*a-b*b
        divisor = dn*h*K+dd*c*(z-K)
        return fraction(-divisor-dd*z*h,divisor)

    f,b = ratio(k,one,D,one)
    v,e = ratio(j,bj,one,D)
    diff,bd = fraction(v*b-e*f,e*b)
    sn,sd = fraction(r*(h-r*c),h*r-c)
    nn,nd = fraction((r*r+r+1)*diff+(r+1)**2*t*bd,r*diff)
    ln,ld = fraction(t*(r+1)*f*bd,b*diff)
    units = open_factors([t,r,r-1,r+1,k,k-1,k+1,k*k+2*k-1,
                          j,j-bj,j+bj,j*j+2*bj*j-bj*bj,D,trace_den,h,c,b,e,diff,bd,
                          sn,sd,sn-sd,sn+sd,sn-r*sd])
    return (nn,nd,sn,sd,ln,ld),units,trace_den


def restrict(poly, coordinates):
    nn,nd,sn,sd,ln,ld = coordinates
    n_max,s_max,_,l_max,*_ = poly.degrees()
    groups = {}
    for (i,j,a,l,d,z,y,e),co in poly.to_dict().items():
        key = (a+d,0,e,d+z)
        group = groups.setdefault((i,j,l,y),{})
        group[key] = group.get(key,0)+co
    parts = [zero,zero]
    for (i,j,l,y),terms in groups.items():
        parts[y] += RING.from_dict(terms)*nn**i*nd**(n_max-i)*sn**j*sd**(s_max-j)*ln**l*ld**(l_max-l)
    return parts


def kept_coefficients(poly, keep):
    """Collect coefficients in the omitted variables without changing ring."""
    groups = {}
    for exp,co in poly.to_dict().items():
        key = tuple(a for i,a in enumerate(exp) if i not in keep)
        remain = tuple(a if i in keep else 0 for i,a in enumerate(exp))
        groups.setdefault(key,{})[remain] = co
    return [RING.from_dict(group) for group in groups.values()]


def quadratic_field_check(coefficients, denominator):
    zeta = sqrt(-2)/2
    parameter = Symbol("D")

    def field(poly):
        sums = {}
        for (i,j,a,b),v in poly.to_dict().items():
            assert i == j == 0
            sums[b] = sums.get(b,0)+Rational(int(v.p),int(v.q))*(1+zeta)**a
        return Poly.from_dict({(b,):v for b,v in sums.items()},parameter,extension=zeta)

    gcd = field(coefficients[0])
    for coeff in coefficients[1:]:
        gcd = gcd.gcd(field(coeff))
        if gcd.degree() == 1:
            break
    assert gcd == Poly(parameter+(1+4*zeta)/3,parameter,extension=zeta)
    assert rem(field(denominator).as_expr(),gcd.as_expr(),parameter,extension=zeta) == 0


def verify_branch(rows, j, bj, shifted):
    coordinates,units,denominator = chart(j,bj)
    def trim(poly):
        return reduce_open(poly,units)

    b0,a0 = restrict(rows[10],coordinates)
    assert trim(a0) == one
    source = []
    pairs = []
    for row in rows[:3]:
        b,a = restrict(row,coordinates)
        val = trim(a0*b-b0*a)
        assert val.degrees()[1] == 1
        source.append(val)
        pairs.append((val.subs({"t":0}),val.derivative(1)))

    (b,a),(f,e),(v,u) = pairs
    P,Q = trim(b*e-a*f),trim(b*u-a*v)
    left,right = [poly.subs({"k":5,"D":4}) for poly in (P,Q)]
    assert left.degrees()[0] == P.degrees()[0] == 7
    assert left.gcd(right).is_constant()
    content = zero
    for coeff in kept_coefficients(P,{2,3}):
        content = content.gcd(coeff)
    assert content.is_constant()

    const,leading = (trim(q) for q in pairs[1])
    first = trim(pairs[0][0])
    first_result = const.resultant(leading,0)
    second_result = const.resultant(first,0)
    assert first_result and second_result
    assert trim(first_result.gcd(second_result)) == one

    coefficients = []
    for poly in (source[1],source[0],source[2]):
        for q in kept_coefficients(poly,{2,3}):
            q = trim(q)
            if q not in coefficients:
                coefficients.append(q)
    coefficients.sort(key=lambda q:(q.degrees()[3],len(q)))
    gcd = zero
    for coeff in coefficients[1:]:
        gcd = trim(gcd.gcd(coefficients[0].resultant(coeff,3)))
        if gcd and gcd.is_constant():
            break
    if shifted:
        expected = 2*k*k-4*k+3
        assert gcd == expected/expected.leading_coefficient()
        quadratic_field_check(coefficients,denominator)
    else:
        assert gcd == one


def main():
    rows,_ = original_data()
    verify_branch(rows,2-k,one,True)
    verify_branch(rows,k+1,k-1,False)
    print("PASS. All reciprocal parents, including both ratio branches and all special fibers, have dimension at most one.")


if __name__ == "__main__":
    main()
