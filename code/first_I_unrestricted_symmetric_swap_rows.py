"""Invariant coordinates in which nil swap exchanges g,h and inverts lambda."""
from functools import cache

from flint import fmpq_mpoly_ctx

from first_I_direct290_phase_parity_rows import normalize,parity_rows

RING = fmpq_mpoly_ctx.get(("c","g","h","a","m","k"))
c,g,h,lam,m,k = RING.gens()
zero = RING.constant(0)


def unit_list(diagonal=False):
    h0 = g if diagonal else h
    theta,y = c*c-g*h0,c+g
    scale = 2*c+g+h0
    a,b = k*k-1,k*k-2*k-1
    q = lam*(1-c)
    first,second = a*q+b*g,a*(q+g)
    pu = 4*theta-m*g*scale
    hn,hd = (1-c)*second-first,first
    gates = [g,h0,lam,c-1,theta,theta-1,scale,c+g-1,c+h0-1,k,k-1,k+1,k*k+2*k-1,
             q+g,first,1-c+h0*lam,pu,4*theta-m*h0*scale,m,m+2,m+3,m+4,
             hn+y*hd,pu*(hn*hn-theta*hd*hd)+4*theta*((y*y+theta)*hd+2*y*hn)*hd]
    units = []
    for gate in gates:
        gate = normalize(gate,units)
        assert gate
        if not gate.is_constant() and gate not in units:
            units.append(gate)
    return units


def symmetric_rows(diagonal=False):
    """Return native necessary equations in (c,g,h,lambda,m=n-3,k), optionally h=g."""
    h0 = g if diagonal else h
    theta,y = c*c-g*h0,c+g
    scale = 2*c+g+h0
    a,b = k*k-1,k*k-2*k-1
    q = lam*(1-c)
    first,second = a*q+b*g,a*(q+g)
    pu = 4*theta-m*g*scale
    units = unit_list(diagonal)

    @cache
    def parent_part(i,j,e):
        return theta**i*y**j*k**e

    out = []
    rows,_ = parity_rows()
    for row in rows:
        groups,exponents = {},[]
        for (i,j,l,p,x,w,e),coeff in row.to_dict().items():
            key = l,p,x,w
            groups[key] = groups.get(key,zero)+coeff*parent_part(i,j,e)
            exponents.append((-l-x,-l,p-l,l-p,x+l-p-w))
        floor = [min(values) for values in zip(*exponents)]
        poly = zero
        for (l,p,x,w),coeff in groups.items():
            poly += (coeff*2**(p-l+w+max(0,-floor[2]))*pu**l*lam**x*g**(-l-x-floor[0])*
                     scale**(-l-floor[1])*first**(p-l-floor[2])*second**(l-p-floor[3])*
                     (1-c)**(x+l-p-w-floor[4]))
        poly = normalize(poly,units)
        if poly and poly not in out:
            out.append(poly)
    assert len(out)==20
    return out
