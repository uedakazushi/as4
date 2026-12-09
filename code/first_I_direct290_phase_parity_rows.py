"""Descend the original physical quadrics on the unrestricted six-coordinate graph."""
from functools import cache

from flint import fmpq_mpoly_ctx

from verify_first_I_diagonal_direct290_global_phase_graph import original_data

COVER = fmpq_mpoly_ctx.get(("z", "y", "L", "P", "X", "W", "Y", "k"))
PREGRAPH = fmpq_mpoly_ctx.get(("theta", "y", "L", "P", "X", "W", "k"))
BASE = fmpq_mpoly_ctx.get(("z", "y", "k"))


def normalize(poly, units):
    if not poly:
        return poly
    for unit in units:
        while not poly % unit:
            poly //= unit
    return poly / poly.leading_coefficient()


def cover_units():
    z,y,L,P,X,W,Y,k = COVER.gens()
    return (z,z-1,z+1,y-z,y+z,y-1,L,X,k,k-1,k+1,k*k+2*k-1,(1+z)*W-2,(1-z)*W-2)


def invariant_units():
    theta,y,L,P,X,W,k = PREGRAPH.gens()
    D = y*y-theta
    N = 3*y*y+theta-L*P*D
    return (theta,theta-1,D,y-1,L,X,k,k-1,k+1,k*k+2*k-1,
            (W-2)**2-theta*W**2,N,N-D,N+D,N-3*D)


@cache
def parent_monomial(j, max_j, plus_power, minus_power, k_power):
    z,y,k = BASE.gens()
    return (1+z)**j*(1-z)**(max_j-j)*(y+z)**plus_power*(y-z)**minus_power*k**k_power


@cache
def graph_monomial(i, b, u, v, h):
    z,y,L,P,X,W,Y,k = COVER.gens()
    N = 3*y*y+z*z-L*P*(y*y-z*z)
    ell_num = L*(2+(y-1)*P)
    d = X*((1+z)*W-2)/2
    Z_over_r = X*((1-z)*W-2)/2
    return N**i*ell_num**b*d**u*Z_over_r**v*Y**h


def cover_row(row):
    """Clear the common denominators from s,r,n,ell,d,Z on the double cover."""
    terms = row.to_dict()
    max_j = max(m[1] for m in terms)
    max_i = max(m[0] for m in terms)
    max_minus = max(m[0]+m[2]+m[3]+m[5] for m in terms)
    groups = {}
    for (i,j,a,b,u,v,h,e),coeff in terms.items():
        exp = i,b,u,v,h
        mon = parent_monomial(j,max_j,a+v+max_i-i,max_minus-a-b-i-v,e)
        groups[exp] = groups.get(exp,BASE.constant(0))+coeff*mon
    result = COVER.constant(0)
    for exp,poly in groups.items():
        val = COVER.from_dict({(a,b,0,0,0,0,0,e): coeff for (a,b,e),coeff in poly.to_dict().items()})
        result += val*graph_monomial(*exp)
    return normalize(result,cover_units())


def parity(poly, index):
    return PREGRAPH.from_dict({(a//2,b,c,d,e,v,j): q for (a,b,c,d,e,v,h,j),q in poly.to_dict().items()
                               if a%2 == index and h == 0})


def parity_rows():
    """Return native necessary rows and a pair (g0,g1) with g0+z*g1 a unit.

    P=T*(X+alpha) and W=T*(X+1) at a physical point. The two components
    of gamma retain their common scale. Each necessary row may be normalized
    separately because both z and its negative represent true candidate data.
    """
    original,gamma = original_data()
    pivot = cover_row(original[10])
    lead,constant = pivot.derivative(6),pivot.subs({"Y":0})
    assert normalize(lead,cover_units()) == 1
    units = invariant_units()
    result = []
    gamma_pair = None
    for i,source in enumerate(original+[gamma]):
        if i == 10:
            continue
        row = cover_row(source)
        slope = row.derivative(6)
        divisor = lead.gcd(slope)
        eliminated = normalize((lead//divisor)*row.subs({"Y":0})-(slope//divisor)*constant, cover_units())
        assert not eliminated.derivative(6)
        pair = tuple(parity(eliminated,j) for j in (0,1))
        if i == len(original):
            gamma_pair = pair
        else:
            for q in pair:
                q = normalize(q,units)
                if q and q not in result:
                    result.append(q)
    assert len(result) == 28 and gamma_pair is not None
    return result,gamma_pair
