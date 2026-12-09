#!/usr/bin/env python3
"""Exact dimension-zero test on the original closed H=0 parent over Q(k)."""
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import resource
import signal
import sys

from flint import fmpq_mpoly, fmpq_mpoly_ctx, nmod_mat, nmod_mpoly_ctx

ROOT = Path(__file__).resolve().parents[1]
BASE = ('certificates/first_I_diagonal_qplus_closed_H_rational_parent_ten_QQ_'
        'known_unit_global_rank_two_unique_phase_parent_Cramer_frame_all_closed_'
        'phase_length_one_n_phase_six_bounded.json.gz')
SHA = '99a262a4a7798d232846bc3d96c12b52478541b48cb3a34c778c468ae7192182'
GOLD = ROOT / 'certificates/first_I_diagonal_qplus_parentfinite.json'
C = fmpq_mpoly_ctx.get(('a', 'j', 't', 'k'))
a, j, t, k = C.gens()
Q = a*j + j*j + 1
MINPOL = k*k + 2*k - 1
PRIME = 65537
KMOD = 0
while (KMOD*KMOD + 2*KMOD - 1) % PRIME:
    KMOD += 1
assert KMOD < PRIME
Cmod = nmod_mpoly_ctx.get(('a','j','t'), PRIME)


def bounded(poly):
    terms = poly.to_dict()
    assert len(terms) <= 100000
    for (x,y,z,h), c in terms.items():
        assert 2*x + 3*y + 4*z <= 100 and h <= 100
        assert max(abs(int(c.numerator)).bit_length(), int(c.denominator).bit_length()) <= 40000
    return poly


def product(f, g):
    raw = bounded(f*g)
    quotient, reduced = divmod(raw, MINPOL)
    assert bounded(quotient*MINPOL) + reduced == raw
    return bounded(reduced)


def exact_div(f, g):
    quotient, rem = divmod(f, g)
    assert not rem and bounded(quotient*g) == f
    return bounded(quotient)


def parse_base(expr):
    return bounded(fmpq_mpoly(expr, C))


def minor(rows, triple):
    # Cancel Q^2 t in each cofactor term before multiplication.
    total = C.constant(0)
    for h in range(3):
        i, b, c = (triple[(h+v)%3] for v in range(3))
        coef = rows[i][2]
        cofactor = bounded(product(rows[b][0], rows[c][1]) - product(rows[b][1],rows[c][0]))
        for unit in (Q, Q, t):
            if not coef % unit:
                coef = exact_div(coef, unit)
            else:
                cofactor = exact_div(cofactor, unit)
        total = bounded(total + product(coef, cofactor))
    for unit in (j, j-1, t+1, -a*j*j + a*j*t + a*j - j*j + 2*j*t + 1):
        total = exact_div(total, unit)
    if triple == (0,1,3):
        total = exact_div(exact_div(total, a-2), a+2)
    return total


def coefficients(F):
    degrees = int(F.degrees()[2])
    coeff = [dict() for _ in range(degrees+1)]
    for (x,y,z,h), value in F.to_dict().items():
        coeff[z][x,y,0,h] = value
    return [C.from_dict(d) for d in coeff]


def shifted_coefficients(F, shift):
    return coefficients(bounded(F.compose(a, j, t+shift, k, ctx=C)))


def valuation(f, divisor):
    assert f
    order = 0
    while not f % divisor:
        f = exact_div(f, divisor)
        order += 1
    return order


def extremal_cost(left, right, maximize):
    m, n = len(left)-1, len(right)-1
    costs = {0: 0}
    for s, row in [(i,left) for i in range(n)] + [(i,right) for i in range(m)]:
        updated = {}
        for mask, v in costs.items():
            for j0, cost in enumerate(row):
                flag = 1 << (s+j0)
                if mask & flag:
                    continue
                key = mask | flag
                score = v + cost
                if key not in updated or (score > updated[key] if maximize else score < updated[key]):
                    updated[key] = score
        costs = updated
    return costs[(1<<(m+n))-1]


def boundary_data(polys):
    orders = {}
    for name, divisor, shift in [('j',j,-1),('j-1',j-1,0),('Q',Q,-1),('a+2',a+2,0)]:
        weights = [[valuation(c, divisor) for c in shifted_coefficients(p, shift)] for p in polys]
        orders[name] = [extremal_cost(weights[0], row, False) for row in weights[1:]]
    assert orders == {'j':[10,13],'j-1':[5,5],'Q':[5,5],'a+2':[4,6]}
    # The only valuation short of the common target is 4 for P012/P013.
    # Verify a shared infinity direction after T=(a+2)t.
    init_coefficients = []
    for f in polys[:2]:
        coeff = coefficients(f)
        assert len(coeff) == 6 and valuation(coeff[3],a+2) == 0
        u = [exact_div(coeff[i],(a+2)**(i-3)).subs({0:-2}) for i in range(3,6)]
        assert u[0] and u[2]
        root_numerator = -(j-1)**2
        assert not bounded(u[0]*j*j + u[1]*root_numerator*j + u[2]*root_numerator**2)
        init_coefficients.append(u)
    return orders


def mod_poly(f):
    terms = {}
    for (x,y,z,h), c in f.to_dict().items():
        old = terms.get((x,y,z),0)
        val = int(c.numerator)*pow(int(c.denominator),-1,PRIME)*pow(KMOD,h,PRIME)
        terms[x,y,z] = (old+val) % PRIME
    return Cmod.from_dict(terms)


def scalar_sylvester(left,right):
    m,n = len(left)-1,len(right)-1
    rows = [[0]*i + left + [0]*(n-i-1) for i in range(n)]
    rows += [[0]*i + right + [0]*(m-i-1) for i in range(m)]
    return int(nmod_mat(m+n,m+n,sum(rows,[]),PRIME).det())


def slice_rank(polys, axis, bounds):
    # Exact nonvanishing by mapping the integral coefficient ring to F_p.
    # No expansion of either plane eliminant or its univariate specialization.
    bound1,bound2 = bounds
    size = bound1+bound2
    cs = [[mod_poly(c).subs({1-axis:17}) for c in coefficients(f)] for f in polys]
    rows = []
    x = 0
    while len(rows) < size:
        x += 1
        aa,jj = (x,17) if axis==0 else (17,x)
        denom = pow(jj,10,PRIME)*pow(jj-1,5,PRIME)*pow(aa+2,5,PRIME)*pow(aa*jj+jj*jj+1,5,PRIME)
        if not denom % PRIME:
            continue
        assert x < PRIME and size*size < 2000000
        sample = [[int(c(aa,jj,0)) for c in rr] for rr in cs]
        res = [scalar_sylvester(sample[0], r)*pow(denom,-1,PRIME)%PRIME for r in sample[1:]]
        rows.append([v*pow(x,i,PRIME)%PRIME for v,lim in zip(res,[bound2,bound1]) for i in range(lim)])
    det = int(nmod_mat(size,size,sum(rows,[]),PRIME).det())
    assert det, 'sliced projective Sylvester map has no certified full rank'
    return {'fixed_coordinate': 'j' if axis==0 else 'a', 'fixed_value':17, 'residual_degree_bounds':bounds,'matrix_dimension':size, 'nonzero_determinant_mod_prime':det, 'last_evaluation_node':x}


def verify():
    data = (ROOT / BASE).read_bytes()
    assert hashlib.sha256(data).hexdigest()==SHA
    base = json.loads(gzip.decompress(data))
    frame = base['fresh_global_parent_rational_Cramer_frame_original_rank_two_unique_phase']
    rows = [[parse_base(s) for s in row] for row in frame['actual_five_quadratic_coefficient_rows']]
    triples = [(0,1,2),(0,1,3),(0,2,4)]
    polys = [minor(rows, ix) for ix in triples]
    orders = boundary_data(polys)
    bounds = []
    for axis in [0,1]:
        co = [[int(c.degrees()[axis]) for c in coefficients(p)] for p in polys]
        degree_D = [10,25][axis]
        bounds.append([extremal_cost(co[0],row,True)-degree_D for row in co[1:]])
    assert bounds == [[45,61],[89,113]]
    slices = [slice_rank(polys,axis,b) for axis,b in enumerate(bounds)]
    return {'base_sha256':SHA, 'minors':triples,'term_counts':[len(f) for f in polys],
            'minor_t_degrees':[int(f.degrees()[2]) for f in polys], 'divisor_order_bounds':orders,
            'shared_pole_direction':'T=-(j-1)^2/j','prime':PRIME,'k_reduction':KMOD,
            'slice_certificates':slices,'biprojective_intersection_bound':45*113+61*89}


if __name__ == '__main__':
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    signal.alarm(120)
    out = json.dumps(verify(),ensure_ascii=False,indent=2)+'\n'
    if sys.argv[1:] == ['--generate']:
        with GOLD.open('x') as f:
            f.write(out)
    else:
        assert not sys.argv[1:] and out == GOLD.read_text()
    print(out)
