"""Finite native endpoint projection, including its two exceptional plane curves."""
from functools import cache

from first_I_ex299_one_sided_endpoint_sources import (
    A,B,V,X,k,N,R,IMOD,ONE,ZERO,UNITS,conjugate,mul,norm,strip,sources,
)
from verify_first_I_ex286_three_nil_sheets import gcd_many

H = N.compose(A,V**2,V,X,k) % IMOD


def coeffs(p,idx):
    groups = [{} for _ in range(p.degrees()[idx]+1)]
    for m,c in p.to_dict().items():
        groups[m[idx]][m[:idx]+(0,)+m[idx+1:]] = c
    return [R.from_dict(group) for group in groups]


def eliminate(f,g,idx,units):
    return strip(f.resultant(g,idx)%IMOD,units)


def substitute(p,vals):
    return p.compose(*(vals.get(j,v) for j,v in enumerate(R.gens()))) % IMOD


def rational_sub(p,idx,num,den):
    blocks = coeffs(p,idx)

    @cache
    def powers(e):
        if not e:
            return ONE,ONE
        a,b = powers(e-1)
        return mul(a,num),mul(b,den)

    return sum((mul(block,mul(powers(e)[0],powers(len(blocks)-e-1)[1]))
                for e,block in enumerate(blocks)),ZERO)


def norm_gcd(rows):
    return gcd_many([norm(p) for p in rows if p])


def scalar_div(x,y):
    ny = norm(y)
    assert ny and ny.is_constant()
    return mul(x,conjugate(y))/ny.leading_coefficient()


def boundary_fibres(rows):
    anchor,*others = rows
    v_one_units = [B,B-1,X,X+1,X+B]
    part = [strip(q.subs({2:1}),v_one_units) for q in rows]
    restrictions = [eliminate(part[0],z,1,v_one_units) for z in part[1:3]]
    assert strip(norm_gcd(restrictions),[4*X*X+1]).is_constant()

    # On H=0 write X=num/den. The field norms of num and den are coprime.
    num,den = -H.subs({3:0}),H.derivative(3)
    assert norm_gcd([num,den]).is_constant()
    h_units = [B,B-V*V,V,V-1,num,den]
    part = [strip(rational_sub(q,3,num,den),h_units) for q in rows]
    restrictions = [eliminate(part[0],z,1,h_units) for z in part[1:]]
    assert strip(norm_gcd(restrictions),[5*V*V+2*V+1]).is_constant()

    candidates = [(ONE,k/2),(ONE,-k/2)]
    for v in ((-1+2*k)/5,(-1-2*k)/5):
        candidates.append((v,scalar_div(substitute(num,{2:v}),substitute(den,{2:v}))))
    for v,x in candidates:
        if not x:
            continue
        vals = {2:v,3:x}
        units = [substitute(q,vals) for q in UNITS if q.degrees()[0]==0]
        values = [strip(substitute(q,vals),units) for q in rows]
        assert norm_gcd(values).is_constant()


def check():
    ((_,(p,q)),(_,(u,v))) = sources()
    rr = eliminate(p,q,0,UNITS)
    auxiliary = [eliminate(a,b,0,UNITS) for a,b in ((p,u),(p,v),(q,u))]
    rows = [rr,*auxiliary]
    assert rr.degrees() == (0,3,6,5,1)
    boundary_fibres(rows)

    # The three necessary plane equations have no common algebraic curve.
    units = [V,X,V-1,H]
    plane = [eliminate(rr,f,1,units) for f in auxiliary]
    assert [q.degrees()[2:4] for q in plane] == [(31,29),(37,29),(41,29)]
    assert norm_gcd(plane).is_constant()

    # The B-cubic never vanishes identically on a remaining fibre.
    bs = coeffs(rr,1)
    assert norm_gcd([eliminate(bs[0],b,3,[V,V-1]) for b in bs[1:]]).is_constant()

    # If three native polynomials vanish identically in A then their displayed
    # coefficients vanish. Their B- and X-resultants exclude this possibility.
    coeff_units = [z for z in UNITS if z.degrees()[0]==0]
    cs = [coeffs(p,0)[1],coeffs(u,0)[2],coeffs(p,0)[0],coeffs(q,0)[1]]
    cs = [strip(f,coeff_units) for f in cs]
    first,second,third = [eliminate(cs[0],f,1,units) for f in cs[1:]]
    assert norm_gcd([eliminate(first,f,3,[V]) for f in (second,third)]).is_constant()
    print("PASS. Shifted one-sided locus finite with at most 2088 endpoint pairs per ratio and at most 3x2 lifts")


if __name__ == "__main__":
    check()
