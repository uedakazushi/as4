"""Two original rows in the endpoint chart on the shifted one-sided locus."""
from functools import cache

from flint import fmpq_mpoly_ctx

import verify_first_I_diagonal_direct294_two_ratio_curves as aff
import verify_first_I_strategy293_equal_ratios_empty as old
from verify_first_I_diagonal_direct290_global_phase_graph import original_data
from verify_first_I_ex286_three_nil_sheets import gcd_many

BASE = fmpq_mpoly_ctx.get(("s", "r", "p", "k", "d"))
R = fmpq_mpoly_ctx.get(("A", "B", "V", "X", "k"))
A, B, V, X, k = R.gens()
ZERO, ONE = R.constant(0), R.constant(1)
IMOD = k*k+1
j = 2-k
c, d = k*k-1, j*j-1
qk, qj = c-2*k, d-2*j
N = (k*(d*X+B*qj)-V**3*j*(c*X+qk)) % IMOD
C = (k*(d*X+B*qj)-V*B*j*(c*X+qk)) % IMOD
UNITS = [B,V,X,A*A-4*B,V*V-A*V+B,X*X+A*X+B,2*X+A,X+V,
         X*V+B,X+1,X+B,V*V-B,N,C,(c*X+qk)%IMOD,(d*X+B*qj)%IMOD]


def mul(a,b):
    return a*b % IMOD


def conjugate(p):
    return R.from_dict({m:c*(-1)**m[-1] for m,c in p.to_dict().items()})


def norm(p):
    return mul(p,conjugate(p))


def strip(p,units):
    """Remove factors in Q(i), omitting field scalars."""
    for u in units:
        if not u or not any(u.degrees()[:4]):
            continue
        uc = conjugate(u)
        while p:
            quotient,remainder = divmod(mul(p,uc),mul(u,uc))
            if remainder:
                break
            p = quotient
    return p/p.leading_coefficient() if p else p


def physical_sources():
    n,L,l,s,r,H,k,d = old.R.gens()
    units = [s,r,H,k,d,k-1,k+1,k-2,k-3,s-1,s+1,H-1,r-1,
             s-r*H,s-r,s-H,r*H-1,s-r*r*H]

    def shift(p):
        return old.strip(p.compose(n,L,l,s,r,H,k,2-k,d),units)

    matrix = [old.linear_row(shift(aff.rows()[j])) for j in (0,1,3)]
    vector = [(-1)**j*old.det3([row[:j]+row[j+1:] for row in matrix]) for j in range(4)]
    degree = max(q.degrees()[5] for q in vector)
    vector = [old.root2(q,degree) for q in vector]
    common = gcd_many(vector)
    endpoint_units = old.endpoint_gates + (k-1,k+1,k-2,k-3)
    assert old.strip(common,endpoint_units).is_constant()
    n0,L0,l0,den = [q//common for q in vector]
    parts = old.coeffs(old.root2(shift(aff.chart(aff.projected_forms()[1]))),(0,1,2))
    high = max(sum(m) for m in parts)
    joint = sum((q*n0**a*L0**b*l0**e*den**(high-a-b-e)
                 for (a,b,e),q in parts.items()),old.zero)
    joint = old.strip(joint,endpoint_units)

    def base(p):
        assert p.degrees()[:3] == (0,0,0)
        return BASE.from_dict({m[3:]:c for m,c in p.to_dict().items()})

    n0,L0,den = map(base,(n0,L0,den))
    s,r,p,k,d = BASE.gens()
    ell = L0+(r+1)*den
    m = r*n0-(r*r+r+1)*den
    E = (s-r)*m+r*(s-1)*ell
    phase_units = [s,r,p,d,k,k-1,k+1,k-2,k-3,k*k+2*k-1,(2-k)**2+2*(2-k)-1,
                   s-1,s+1,r-1,p-1,r-s,p*s-1,r-p,r*p-1,r-s*p,den,m,E,ell]

    def phase_pair(src):
        high = max(m[0]+m[3] for m in src.monoms())
        blocks = [{},{}]
        for (a,b,h,e,t,z,Y,kp),co in src.to_dict().items():
            coeff = blocks[Y].setdefault((a,e),{})
            key = (b,h,z,kp,t+z)
            coeff[key] = coeff.get(key,0)+co
        out = [sum((BASE.from_dict(vals)*n0**a*ell**e*den**(high-a-e)
                    for (a,e),vals in bag.items()),BASE.constant(0)) for bag in blocks]
        g = out[0].gcd(out[1])
        assert all(any(not u % f for u in phase_units) for f,_ in g.factor()[1])
        return [q//g for q in out]

    raw,_ = original_data()
    c0,p0 = phase_pair(raw[10])
    c1,p1 = phase_pair(raw[1])
    # The original Q10 coefficient of Y is an established phase unit.
    g = p0.gcd(p1)
    return base(joint),old.strip((p0//g)*c1-(p1//g)*c0,phase_units)


def endpoint_parts(src):
    """Substitute s=(X+a)/(X+b), r=(V-a)/(V-b), p=rb/a, d=a."""
    ring = fmpq_mpoly_ctx.get(("a","b","V","X","k"))
    a,b,v,x,k = ring.gens()
    terms = src.to_dict()
    high_s = max(m[0] for m in terms)
    high_r = max(m[1]+m[2] for m in terms)
    high_a = max(m[2]-m[4] for m in terms)
    blocks = {}
    for (s,r,p,e,d),co in terms.items():
        group = blocks.setdefault((s,r+p),{})
        group[high_a+d-p,p,0,0,e] = co
    value = sum((ring.from_dict(group)*(x+a)**s*(x+b)**(high_s-s)
                 *(v-a)**r*(v-b)**(high_r-r) for (s,r),group in blocks.items()),ring.constant(0))
    units = [a,b,v,x,a-b,v-a,v-b,x+a,x+b,2*x+a+b,x+v,x*v+a*b,
             x+1,x+a*b,v*v-a*b,k-1,k+1,k-2,k-3,k]
    value = old.strip(value,units)

    @cache
    def trace(e,odd):
        if e == 0:
            return ZERO if odd else 2*ONE
        if e == 1:
            return ONE if odd else A
        return A*trace(e-1,odd)-B*trace(e-2,odd)

    result = []
    for odd in (False,True):
        groups = {}
        for (a,b,h,x,k),co in value.to_dict().items():
            row = groups.setdefault(abs(a-b),{})
            m = (0,min(a,b),h,x,k)
            sign = (a>b)-(a<b) if odd else 1
            row[m] = row.get(m,0)+sign*co
        p = sum((trace(e,odd)*R.from_dict(group) for e,group in groups.items()),ZERO)
        # Apply the two actual endpoint exchanges before specializing either ratio.
        units = UNITS[:12]+[R.gen(4)-1,R.gen(4)+1,R.gen(4)-2,R.gen(4)-3,R.gen(4)]
        p = old.strip(p,units)
        groups = {}
        high_b = max(m[0]+m[1]+m[3] for m in p.monoms())
        high_v = p.degrees()[2]
        for (a,b,v,x,e),co in p.to_dict().items():
            groups.setdefault(e,{})[a,high_b-a-b-x,high_v-v,x,0] = co
        swapped = sum((R.from_dict(row)*(2-R.gen(4))**e for e,row in groups.items()),ZERO)
        result.append([strip(row%IMOD,UNITS[:12]) for row in (p,swapped)])
    return result


def sources():
    return [endpoint_parts(q) for q in physical_sources()]
