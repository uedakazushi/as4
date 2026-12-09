"""Native matching and original quadric equations on j=2-k and Aa!=1."""
from functools import cache, reduce

from flint import fmpq_mpoly_ctx

from verify_first_I_diagonal_direct290_global_phase_graph import original_data
from verify_first_I_diagonal_direct294_two_ratio_curves import chart, rows
from verify_first_I_strategy293_equal_ratios_empty import (
    R, n, L, l, s, r, H, k, d, zero, strip, coeffs, root2, linear_row, det3,
    projected_forms, endpoint_gates,
)

OLD = fmpq_mpoly_ctx.get(("s","r","h","k","d"))
COVER = fmpq_mpoly_ctx.get(("a","b","V","X","k"))
ENDPOINT = fmpq_mpoly_ctx.get(("A","B","V","X","k"))
BRANCH_UNITS = (s,r,H,k,d,k-1,k+1,k-2,k-3,s-1,s+1,H-1,r-1,s-r*H,s-r,s-H,r*H-1,s-r*r*H)


def shift(q):
    return strip(q.compose(n,L,l,s,r,H,k,2-k,d),BRANCH_UNITS)


@cache
def cramer():
    affine = rows()
    a = [linear_row(shift(affine[i])) for i in (0,1,3)]
    vector = [(-1)**j*det3([row[:j]+row[j+1:] for row in a]) for j in range(4)]
    max_h = max(f.degrees()[5] for f in vector)
    vector = [root2(q,max_h) for q in vector]
    common = reduce(lambda f,g:f.gcd(g),vector)
    assert strip(common,endpoint_gates+(k-1,k+1)) == 1
    return tuple(f//common for f in vector)


def old_ring(q):
    return OLD.from_dict({(s,r,h,k,d): c for (_,_,_,s,r,h,k,d),c in q.to_dict().items()})


def matched_quadric(i):
    w0,w1,w2,den = cramer()
    f = root2(shift(chart(projected_forms()[i])))
    blocks = coeffs(f,(0,1,2))
    degree = max(sum(m) for m in blocks)
    q = sum((p*w0**a*w1**b*w2**c*den**(degree-a-b-c) for (a,b,c),p in blocks.items()),zero)
    return old_ring(strip(q,endpoint_gates+(k-1,k+1,k-2,k-3)))


@cache
def physical_base():
    s,r,h,k,d = OLD.gens()
    p0,p1,_,den = map(old_ring,cramer())
    M = r*p0-(r*r+r+1)*den
    ell = p1+(r+1)*den
    E = (s-r)*M+r*(s-1)*ell
    units = (s,r,h,d,k,k-1,k+1,k-2,k-3,k*k+2*k-1,(2-k)**2+2*(2-k)-1,
             s-1,s+1,r-1,h-1,r-s,h*s-1,r-h,r*h-1,r-s*h,den,M,E,ell)
    return p0,ell,den,units


def original_pair(q):
    p0,ell,den,units = physical_base()
    src = q.to_dict()
    degree = max(m[0]+m[3] for m in src)
    parts = []
    for yy in (0,1):
        groups = {}
        for (i,s,r,h,u,v,y,k),c in src.items():
            if y == yy:
                coeff = groups.setdefault((i,h),{})
                mon = s,r,v,k,u+v
                coeff[mon] = coeff.get(mon,0)+c
        parts.append(sum((OLD.from_dict(row)*p0**i*ell**h*den**(degree-i-h)
                          for (i,h),row in groups.items()),OLD.constant(0)))
    common = parts[0].gcd(parts[1])
    assert all(any(not u%f for u in units) for f,_ in common.factor()[1])
    return tuple(v//common for v in parts)


@cache
def s_factor(i,max_s):
    a,b,V,X,k = COVER.gens()
    return (X+a)**i*(X+b)**(max_s-i)


@cache
def r_factor(j,max_r):
    a,b,V,X,k = COVER.gens()
    return (V-a)**j*(V-b)**(max_r-j)


def endpoint_cover(q):
    a,b,V,X,k = COVER.gens()
    data = q.to_dict()
    max_s = max(m[0] for m in data)
    max_r = max(m[1]+m[2] for m in data)
    power = max(m[2]-m[4] for m in data)
    groups = {}
    for (i,j,h,e,d),co in data.items():
        groups.setdefault((i,j+h),{})[(power+d-h,h,0,0,e)] = co
    result = sum((COVER.from_dict(row)*s_factor(i,max_s)*r_factor(j,max_r)
                  for (i,j),row in groups.items()),COVER.constant(0))
    units = (a,b,V,X,a-b,V-a,V-b,X+a,X+b,2*X+a+b,X+V,X*V+a*b,X+1,X+a*b,
             V*V-a*b,k-1,k+1,k-2,k-3,k)
    return strip(result,units)


@cache
def symmetric_power(degree,odd):
    A,B,V,X,k = ENDPOINT.gens()
    if degree == 0:
        return ENDPOINT.constant(0 if odd else 2)
    if degree == 1:
        return ENDPOINT.constant(1) if odd else A
    return A*symmetric_power(degree-1,odd)-B*symmetric_power(degree-2,odd)


def descend(f):
    A,B,V,X,k = ENDPOINT.gens()
    units = (B,V,X,A*A-4*B,V*V-A*V+B,X*X+A*X+B,2*X+A,X+V,X*V+B,X+1,X+B,
             V*V-B,k,k-1,k+1,k-2,k-3)
    parts = []
    for odd in (False,True):
        groups = {}
        for (i,j,h,x,e),c in f.to_dict().items():
            if odd and i == j:
                continue
            coeffs = groups.setdefault(abs(i-j),{})
            mon = 0,min(i,j),h,x,e
            coeffs[mon] = coeffs.get(mon,0)+(-c if odd and i<j else c)
        q = sum((ENDPOINT.from_dict(row)*symmetric_power(degree,odd) for degree,row in groups.items()),
                ENDPOINT.constant(0))
        parts.append(strip(q,units))
    return tuple(parts)


@cache
def native_data():
    return original_data()


@cache
def original_quadric(i):
    """The Cramer-substituted native Q_i after the unit Q_10 slope, or gamma for i=15."""
    source,gamma = native_data()
    assert i != 10
    f0,l0 = original_pair(source[10])
    units = physical_base()[3]
    assert strip(l0,units) == 1
    f,l = original_pair(gamma if i == 15 else source[i])
    common = l.gcd(l0)
    return strip((l0//common)*f-(l//common)*f0,units)


def phase_sources(indices):
    """Even/odd Q_i after eliminating Q_10; 'a1' etc. specify native matching rows."""
    result = {}
    for i in indices:
        q = matched_quadric(int(i[1:])) if isinstance(i,str) and i.startswith("a") else original_quadric(i)
        if q:
            result[i] = descend(endpoint_cover(q))
    return result
