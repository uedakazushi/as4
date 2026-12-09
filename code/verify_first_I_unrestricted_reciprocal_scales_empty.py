"""Rule out both pairing scales on all reciprocal nil-parent flags."""
from itertools import combinations

from flint import fmpq_mpoly_ctx

from verify_first_I_diagonal_direct290_global_phase_graph import original_data

RING = fmpq_mpoly_ctx.get(("r","t","k"))
r,t,k = RING.gens()
one,zero = RING.constant(1),RING.constant(0)


def fraction(numerator, denominator):
    assert denominator
    common = numerator.gcd(denominator)
    return numerator//common, denominator//common


def open_factors(values):
    factors = []
    for value in values:
        assert value
        for factor,_ in value.factor()[1]:
            if factor not in factors:
                factors.append(factor)
    return factors


def reduce_open(poly, units):
    if not poly:
        return poly
    for unit in units:
        while not poly%unit:
            poly //= unit
    return poly/poly.leading_coefficient()


def positive_chart(j, b):
    # j/b is the second intrinsic parameter. h/c is the reciprocal trace eta.
    A = j*(k*k-1)*b+k*(j*j-b*b)
    B = k*(j*j-2*b*j-b*b)+j*b*(k*k-2*k-1)
    h,c = fraction(B,A)

    def parent_ratio(num, den):
        beta = 2*num*den
        K = num*num-den*den
        divisor = h*K+c*(beta-K)
        return fraction(-divisor-beta*h, divisor)

    f,bf = parent_ratio(k,one)
    g,bg = parent_ratio(j,b)
    diff,bd = fraction(g*bf-bg*f,bg*bf)
    sn,sd = fraction(r*(h-r*c),h*r-c)
    nn,nd = fraction((r*r+r+1)*diff+(r+1)**2*t*bd,r*diff)
    en,ed = fraction(t*(r+1)*f*bd,bf*diff)
    units = open_factors([t,r,r-1,r+1,k,k-1,k+1,k*k+2*k-1,
                          j,j-b,j+b,j*j+2*b*j-b*b,A,h,c,bf,bg,diff,bd,
                          sn,sd,sn-sd,sn+sd,sn-r*sd])
    return (nn,nd,sn,sd,en,ed),units


def restrict_row(poly, chart):
    nn,nd,sn,sd,en,ed = chart
    n_max,s_max,_,ell_max,*_ = poly.degrees()
    groups = {}
    for (i,j,a,l,d,z,y,e),coeff in poly.to_dict().items():
        key = (a+d,0,e)
        group = groups.setdefault((i,j,l,y),{})
        group[key] = group.get(key,0)+coeff
    parts = [zero,zero]
    for (i,j,l,y),terms in groups.items():
        parts[y] += RING.from_dict(terms)*nn**i*nd**(n_max-i)*sn**j*sd**(s_max-j)*en**l*ed**(ell_max-l)
    return parts


def eliminate(rows, second_ratio):
    chart,units = positive_chart(*second_ratio)
    b0,a0 = restrict_row(rows[10],chart)
    assert reduce_open(a0,units) == one
    coeffs = []
    for row in rows[:6]:
        b,a = restrict_row(row,chart)
        residual = reduce_open(a0*b-b0*a,units)
        assert residual.degrees()[1] <= 1
        coeffs.append((residual.subs({"t":0}),residual.derivative(1)))

    minors = []
    for (b,a),(d,c) in combinations(coeffs,2):
        minor = reduce_open(b*c-a*d,units)
        if minor and minor not in minors:
            minors.append(minor)
    minors.sort(key=lambda q:(q.degrees()[0],len(q)))
    common = zero
    for minor in minors[1:]:
        scalar = minors[0].resultant(minor,0)
        assert scalar.degrees()[0]<=0 and scalar.degrees()[1]<=0
        common = common.gcd(scalar)
        if common and reduce_open(common,units) == one:
            return
    raise AssertionError("the closed trace still has a common root")


def check():
    rows,_ = original_data()
    for num,den in ((2-k,one),(k+1,k-1)):
        eliminate(rows,(num,den))
    print("PASS. Both pairing scales are empty on all reciprocal-parent flags.")


if __name__ == "__main__":
    check()
