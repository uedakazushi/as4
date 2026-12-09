"""Reconstruct a normalized phase when the first finite ordinary ratio is zero."""
from functools import cache, reduce
from math import prod
import json

from flint import fmpq_mpoly, fmpq_mpoly_ctx

from first_I_ex311_ordinary_joint import (A, AXES, C, DATA, J, O, R, TWELVE, Z,
    a, c, d, determinant, incidence, j, k, linear, original, strip, u, x, y)

BASIS = (x, y, C, c)
UNITS = (u, u-1, u+1, A, a, d)
PIVOTS = {
    (False, False): ((5,0),(0,8),(4,1),(1,7),(8,10),(2,11),(19,9),(12,3),(25,4),(18,5),(10,2),(20,6)),
    (False, True): ((5,0),(18,4),(0,8),(4,1),(2,11),(23,2),(8,7),(1,10),(12,3),(25,5),(24,6)),
    (True, False): ((5,0),(0,8),(4,1),(1,7),(8,10),(2,11),(12,3),(25,4),(18,5),(6,2),(10,6),(13,9)),
    (True, True): ((5,0),(18,4),(0,8),(4,1),(2,11),(8,7),(1,10),(12,3),(25,5),(13,6),(17,2)),
}


def normalize(f, units):
    if not f:
        return Z
    v = strip([f], units)[0]
    return v/v.leading_coefficient()


def phase(ratio, intersect):
    par = A if intersect else a
    units = UNITS + (() if intersect else (A-a,))
    if ratio == j:
        units += (j, j-1, j+1)
    rows = incidence((0,u,-1,0),(A,0,C,1),Z) + incidence((0,1,-u,0),(par,0,c,1),ratio)
    rows = [r+[Z] for r in rows]
    rows[12][-1], rows[25][-1] = O, d
    left = {i:strip(r,units) for i,r in enumerate(rows)}
    pivots = []
    for idx, col in PIVOTS[not ratio, intersect]:
        pivot = left.pop(idx)
        assert normalize(pivot[col],units) == O
        pivots.append((col,pivot))
        for i,row in left.items():
            if row[col]:
                left[i] = strip([pivot[col]*z-row[col]*v for z,v in zip(row,pivot)],units)
    assert all(not any(row[:12]) for row in left.values())
    vals = {12:O}
    if intersect:
        vals[9] = k  # Independent parameter for the free phase v_9. The physical first ratio is zero.
    for col,row in reversed(pivots):
        val = -sum((row[i]*z for i,z in vals.items()),Z)
        g = val.gcd(row[col])
        denom = row[col]/g
        vals = {i:z*denom for i,z in vals.items()}
        vals[col] = val/g
    theta = strip([vals[i] for i in range(13)],units)
    assert normalize(theta[-1],units) == O
    return theta, {i:normalize(r[-1],units) for i,r in left.items() if r[-1]}, units


@cache
def quadrics():
    data = json.loads(DATA.with_name('scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text())
    texts = data['known_six_quadrics']+[r['quadric'] for r in data['records']]+[data['reflected_quadric']]
    ring = fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(12))+('x','y','t'))
    return [fmpq_mpoly(q,ring) for q in texts]


def quadric(theta, i, units):
    poly = quadrics()[i]
    deg = poly.degrees()[-1]
    return normalize(sum((q*x**m[12]*y**m[13]*(u*u+1)**m[14]*u**(deg-m[14])
                        *prod(theta[h]**e for h,e in enumerate(m[:12]) if e)
                        for m,q in poly.to_dict().items()),Z),units)


def substitute(f, images):
    if not f:
        return Z
    degrees = f.degrees()
    return sum((z*prod(n**i*den**(g-i) for (n,den),i,g in zip(images,m,degrees))
                for m,z in f.to_dict().items()),Z)


def univariate_sub(f, idx, numerator, denominator):
    if not f:
        return Z
    degree = f.degrees()[idx]
    return sum((q*numerator**m[idx]*denominator**(degree-m[idx])
                *prod(v**e for i,(v,e) in enumerate(zip(R.gens(),m)) if i!=idx and e)
                for m,q in f.to_dict().items()),Z)


def degree(f):
    return max((sum(m[i] for i in AXES) for m in f.monoms()),default=0)


def graph(rows, cols, origin, units):
    """Cramer's rule in the four base coordinates. x,y now denote free displacements."""
    M = [linear(f) for f in rows]
    assert all(sum((w*q for w,q in zip(row,origin)),Z)==0 for row in M)
    chosen = [[row[i] for i in cols] for row in M]
    det = determinant(chosen)
    assert normalize(det,units) == O
    free = [i for i in range(4) if i not in cols]
    displacement = list(zip(free,(x,y)))
    assert len(displacement) == len(free)
    scale = det*origin[-1]
    pars = [Z]*4+[scale]
    for i,v in displacement:
        pars[i] = det*origin[i]+scale*v
    for pos,idx in enumerate(cols):
        B = [r.copy() for r in chosen]
        for i,row in enumerate(M):
            B[i][pos] = -sum((row[q]*v for q,v in displacement),Z)
        pars[idx] = det*origin[idx]+origin[-1]*determinant(B)
    common = reduce(lambda a,b:a.gcd(b),pars)
    assert normalize(common,units)==O
    return [r/common for r in pars]


def pullback(f, pars, total=None):
    if not f:
        return Z
    if total is None:
        total = degree(f)
    return sum((q*pars[-1]**(total-sum(m[i] for i in AXES))
                *prod((pars[AXES.index(i)] if i in AXES else R.gens()[i])**e
                      for i,e in enumerate(m) if e) for m,q in f.to_dict().items()),Z)


def origin(par):
    return [u*u*A+u*A*A*par*par+par, u*u*A*A*par+u+A*par*par,
            -u*A-A*A*par*par, -u*u*A*A*par*par-u*par, u*A*par]


def main_pf(theta, pars, units, special=lambda r:r):
    top = max(map(degree,theta))
    vals = strip([pullback(w,pars,top) for w in theta],units)
    entries = {ix:sum((pullback(special(f),pars,2)*v for f,v in zip(row,vals)),Z)
               for ix,row in zip(TWELVE,original()[1]) if ix[1]<6}
    @cache
    def pf(ii):
        if not ii:
            return O
        return sum(((-1)**(n-1)*entries[ii[0],ii[n]]*pf(ii[1:n]+ii[n+1:])
                    for n in range(1,len(ii))),Z)
    return normalize(pf(tuple(range(6))),units)
