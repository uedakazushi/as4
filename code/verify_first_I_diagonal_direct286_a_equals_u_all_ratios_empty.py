"""Exclude the physical A=u divisor via the two actual nil parents."""
from functools import cache
from hashlib import sha256
from itertools import product
from math import comb
import gzip
import json

from flint import fmpq_mpoly, fmpq_mpoly_ctx

from verify_first_I_diagonal_direct280_r_one_commuting_empty import DIGEST, OLD, ORIGINAL, ROOT, normalize
from verify_first_I_diagonal_direct285_r_one_all_ratios_empty import replay

CERT = ROOT / "certificates/first_I_diagonal_direct286_a_equals_u_all_ratios_empty.json.gz"
PARENT = fmpq_mpoly_ctx.get(("n","s","ell","k"))
PHASE = fmpq_mpoly_ctx.get(("n","s","ell","d","Z","Y","k"))
GRAPH = fmpq_mpoly_ctx.get(("s","ell","x","t","Y","k"))
PLANE = fmpq_mpoly_ctx.get(("s","ell","x","t","k"))
INVARIANT = fmpq_mpoly_ctx.get(("a","L","x","T","k"))
LINEAR = ((1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1))


def normalize_poly(p, units):
    if not p:
        return p
    for u in units:
        while not p % u:
            p //= u
    return p / p.leading_coefficient()


def original_row(row, mons):
    n,s,ell,k = PARENT.gens()
    one = PARENT.constant(1)
    units = (n,n-1,n+1,n-3,s,s-1,s+1,k,k-1,k+1,k*k+2*k-1,ell)
    low = min(j+a-b for p in row for _,j,a,b,_ in p.to_dict())
    values = []
    for p in row:
        val = PARENT.constant(0)
        for (i,j,a,b,c), coeff in p.to_dict().items():
            exponent = j+a-b-low
            assert exponent >= 0 and not exponent % 2
            val += coeff*n**i*s**(exponent//2)*(ell-s-1)**b*k**c
        values.append(val)
    values = normalize(values, units)
    den = 2*(s*s-1)
    first = ((LINEAR[0],-one),(LINEAR[1],-s),(LINEAR[3],-2*s))
    second = ((LINEAR[1],one),(LINEAR[3],-one))
    out = {t: PARENT.constant(0) for t in mons}
    for val,t in zip(values,mons):
        for u in product(first, repeat=t[0]):
            for v in product(second, repeat=t[1]):
                coeff = val*den**(2-t[0])*2**(2-t[1])
                dest = [0,0,t[2],t[3]]
                for exp,scale in u+v:
                    dest = [a+b for a,b in zip(dest,exp)]
                    coeff *= scale
                out[tuple(dest)] += coeff
    out = normalize([out[t] for t in mons], units)
    return PHASE.from_dict({(a,b,c,*t[:3],i): q for t,p in zip(mons,out) for (a,b,c,i),q in p.to_dict().items()})


def sources():
    assert sha256(ORIGINAL.read_bytes()).hexdigest() == DIGEST
    with gzip.open(ORIGINAL, "rt") as stream:
        old = json.load(stream)
    data = old["fresh_all15_literal_original_Q_in_physical_beta_unit_phase"]["all15_literal_original_Q_in_physical_unit_phase"]
    assert [r["owner"] for r in data] == list(range(15))
    matrix = [{tuple(t): fmpq_mpoly(v, OLD) for t,v in r["actual_x0_x1_x2_b_quadric"]} for r in data]
    mons = sorted(set().union(*(set(r) for r in matrix)))
    assert len(mons) == 9 and all(sum(t) == 2 and t[2] <= 1 for t in mons)
    return [original_row([r.get(t,OLD.constant(0)) for t in mons], mons) for r in matrix]


def graph_rows(rows):
    s,ell,x,t,Y,k = GRAPH.gens()
    denom = s*(k*k-1)
    num = (k*k-1)*(s*s+s+1)-ell*t*((k*k-1)*x+k*k-2*k-1)
    w = t*(x+1)
    d, Z = x*(w-1), x*(w-s)
    units = (s,s-1,s+1,ell,x,k,k-1,k+1,k*k+2*k-1,num,num-denom,num+denom,num-3*denom,w-1,w-s)
    result = []
    for old in rows:
        groups = {}
        power = old.degrees()[0]
        for (i,j,a,u,v,h,b), coeff in old.to_dict().items():
            groups.setdefault((i,u,v,h), {})[(j,a,0,0,0,b)] = coeff
        f = GRAPH.constant(0)
        for (i,u,v,h), values in groups.items():
            f += GRAPH.from_dict(values)*denom**(power-i)*num**i*d**u*Z**v*Y**h
        result.append(normalize_poly(f, units))
    return result, units


def phase_coeff(p, degree):
    return PLANE.from_dict({e[:4]+e[5:]: c for e,c in p.to_dict().items() if e[4] == degree})


def eliminate(rows, units):
    assert all(f.degrees()[4] <= 1 for f in rows)
    const = [phase_coeff(p,0) for p in rows]
    lead = [phase_coeff(p,1) for p in rows]
    units = [phase_coeff(p,0) for p in units]
    s,_,x,_,k = PLANE.gens()
    assert lead[10] == 4*x*s*(s-1)*(s+1)*(k-1)**2*(k+1)
    result = []
    for i,(b,c) in enumerate(zip(const,lead)):
        if i == 10:
            continue
        d = c.gcd(lead[10])
        p = (lead[10]//d)*b-(c//d)*const[10]
        if p:
            result.append(normalize_poly(p, units))
    return result


def descend(rows):
    a,L,x,T,k = INVARIANT.gens()
    den = k*k-1
    num = den*(a+1)-(a+2)*L*T*(den*x+k*k-2*k-1)
    w = T*(x+1)
    units = (a-2,a+2,L,x,k,k-1,k+1,k*k+2*k-1,num,num-den,num+den,num-3*den,(a+2)*w*(w-1)+1)
    zero, one = INVARIANT.constant(0), INVARIANT.constant(1)

    @cache
    def power(e):
        if not e:
            return one, zero
        if e < 0:
            u,v = power(-e)
            return u+a*v, -v
        u,v = power(e-1)
        return -v, u+a*v

    result = []
    for p in rows:
        terms = p.to_dict()
        low = min(i for i,_,_,_,_ in terms)
        high = max(i+j+v for i,j,_,v,_ in terms)
        shift = (low+high)//2
        A, B = zero, zero
        for (i,j,h,v,b), coeff in terms.items():
            monomial = coeff*L**j*x**h*T**v*k**b
            for e in range(j+v+1):
                m = monomial*comb(j+v,e)
                u,w = power(i+e-shift)
                A += u*m
                B += w*m
        for f in (A,B):
            f = normalize_poly(f,units)
            if f and f not in result:
                result.append(f)
    assert len(result) == 22
    return result, units


def check():
    with gzip.open(CERT, "rt") as stream:
        packet = json.load(stream)
    rows = sources()
    n,s,ell,d,Z,Y,k = PHASE.gens()
    units = (n,n-1,n+1,n-3,s,s-1,s+1,k,k-1,k+1,k*k+2*k-1,ell,d,Z,Z-d)
    end, counts = replay(packet["graph"], PHASE, units, rows)
    M = n*s-s*s-s-1
    equation = (k*k-1)*(d-Z)*(s+d-Z-1)*M+ell*(s*d-Z)*((k*k-1)*(d-Z)+(k*k-2*k-1)*(s-1))
    assert end in (equation,-equation)
    transformed, units = graph_rows(rows)
    result, units = descend(eliminate(transformed,units))
    end, rest = replay(packet["unit"], INVARIANT, units, result)
    assert end.is_constant() and end
    counts.update(rest)
    print("PASS A=u unrestricted original and reversed physical parents", dict(counts))


if __name__ == "__main__":
    check()
