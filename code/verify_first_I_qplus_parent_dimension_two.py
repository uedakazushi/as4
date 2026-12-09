#!/usr/bin/env python3
"""Transverse first jets and codimension two for the general qplus parent image."""
import argparse
from functools import lru_cache
import hashlib
import math
import resource
import signal
import time

from flint import fmpq_mpoly, nmod_mat, nmod_poly

from first_I_reflected_regular_points import ROOT, archive
from fixed_certificate_archive import write_new_archive
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient, primitive
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from verify_first_I_diagonal_qplus_general_h_zero_H_unit import CERT as BASE

CERT = 'certificates/first_I_qplus_parent_dimension_two.json.gz'
ROW1 = list(range(9))
ROW2 = [0,2,3,6,8,9,10,11,13]


def det(a, c, rows):
    """Accumulate each leading minor once. Track the entire chain of minors."""
    minors = {0:a.o}
    terms = sum(len(G) for row in rows for G in row) + 1
    for row in rows:
        new = {}
        for mask, h in minors.items():
            for j,g in enumerate(row):
                if not g or not h or mask & (1<<j):
                    continue
                m = mask | (1<<j)
                sign = -1 if (mask >> j).bit_count()%2 else 1
                new[m] = a.bound(new.get(m,a.z)+sign*c.red(a.pmul(h,g)))
        minors = new
        terms += sum(map(len,minors.values()))
        assert terms <= 100000
    return minors.get((1<<len(rows))-1,a.z), terms


def first_jet(a,c,M,mons,which):
    t,s,r,l,k = a.C.gens()
    on_J = which == 'J'
    if on_J:
        # The first variable here is the genuine parameter t; n=1+t+1/t.
        point = [2*t*(t+s), 2*t*(1-s*s), -(2*t**3+t*t+3*t*s+2*s), a.z]
    else:
        # On ell=0 the first variable is the unchanged n.
        point = [2*(s+1), 2*(1-s*s), -t*(s+1)-2*s, a.z]

    def sub(G,degree):
        if not on_J:
            return coefficient(a,G,3,0)
        result = a.z
        for (i,j,h,e,v), scalar in G.to_dict().items():
            value = scalar*(t*t+t+1)**i*(-(t-1)*(t-r))**e * t**(degree-i-e)*s**j*r**h*k**v
            result = a.bound(result+a.bound(value))
        return result

    def mon(m):
        return a.bound(math.prod(x**d for x,d in zip(point,m)))

    rows = []
    for elements in M:
        degree = max(i+e for G in elements for i,j,h,e,v in G.to_dict())
        values = [sub(g,degree) for g in elements]
        assert not a.bound(sum(a.pmul(g,mon(m)) for g,m in zip(values,mons)))
        row = []
        for j in [1,2,3]:
            v = a.z
            for G,m in zip(values,mons):
                if m[j]:
                    mm = list(m)
                    mm[j] -= 1
                    v = a.bound(v+m[j]*a.pmul(G,mon(mm)))
            row.append(v)
        row.append(a.bound(sum(a.pmul(sub(g.derivative('l'),degree),mon(m))
                               for g,m in zip(elements,mons))))
        # Division by nonzero functions is only in the generic residue field
        # of the boundary divisor, to prove a polynomial valuation.
        g = a.z
        for Q in row:
            for j in range(2):
                g = g.gcd(coefficient(a,Q,4,j))
        assert g
        reduced = [a.bound(Q//g) for Q in row]
        assert [a.pmul(g,Q) for Q in reduced] == row
        rows.append(reduced)
    choice = [rows[i] for i in [10,1,3]]
    cof = [(-1)**j*det(a,c,[[x for h,x in enumerate(row) if h!=j] for row in choice])[0]
           for j in range(4)]
    assert cof[3]
    g = a.z
    for Q in cof:
        for j in range(2):
            g = g.gcd(coefficient(a,Q,4,j))
    direction = [a.bound(Q//g) for Q in cof]
    assert [a.pmul(g,Q) for Q in direction] == cof
    for row in rows:
        assert not c.red(a.bound(sum(a.pmul(q,v) for q,v in zip(row,direction))))
    terms = sum(len(q) for row in M+rows for q in row)+sum(map(len,cof+direction))
    assert terms <= 100000
    return {'point':list(map(str,point)), 'transverse_jacobian_kernel':list(map(str,direction)),
            'canonical_direction_terms':list(map(len,direction)),'phase_terms':terms}


def degree(M,ids,var):
    costs = [[int(g.degrees()[var]) if g else -1000 for g in M[i]] for i in ids]

    @lru_cache(None)
    def rec(mask):
        i = mask.bit_count()
        if i == 9:
            return 0
        return max(costs[i][j]+rec(mask|(1<<j)) for j in range(9) if not mask&(1<<j))
    return rec(0)


def certify():
    start = time.monotonic()
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    packet = archive(BASE)['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    c = Closed()
    a = c.a
    n,s,r,l,k = a.C.gens()
    mons = [tuple(row) for row in packet['actual_phase2_monomials']]
    assert len(mons)==9 and mons[-1]==(2,0,0,0)
    M = []
    for row in packet['actual_original_physical_closed_Q']:
        decoded = [a.decode(v) for v in row]
        assert len(decoded)==9 and all(den==a.o for _,den in decoded)
        M.append([num for num,_ in decoded])
    assert len(M)==15
    J = fmpq_mpoly(packet['actual_general_J'],a.C)
    N = n*n+n+1
    L = -(n-1)*(n-r)
    assert not a.bound(sum(q*N**i * n**(2-i-e) * L**e * s**j*r**h*k**v
                           for (i,j,h,e,v),q in J.to_dict().items()))
    B = coefficient(a,J,3,1)
    assert a.bound(B*B-4*coefficient(a,J,3,0)) == (n-3)*(n+1)*(r-1)**2
    assert coefficient(a,J,3,2) == a.o
    jets = {which:first_jet(a,c,M,mons,which) for which in ['ell','J']}

    dl1,dl2 = [degree(M,ids,3) for ids in [ROW1,ROW2]]
    assert (dl1,dl2) == (16,17)
    top = [[coefficient(a,g,3,int(g.degrees()[3])) if g else a.z for g in M[i]] for i in ROW1]
    # Every permutation has precisely this total weight, not merely an upper bound.
    col_degrees = [int(g.degrees()[3]) for g in M[ROW1[0]]]
    row_degrees = [int(M[i][0].degrees()[3])-col_degrees[0] for i in ROW1]
    assert sum(col_degrees)+sum(row_degrees)==16
    assert all(int(M[i][j].degrees()[3]) == row_degrees[i]+col_degrees[j]
               for i in ROW1 for j in range(9))
    units = [s,r,s-1,s+1,r-1]
    scales = []
    for direction in range(2):
        for i in range(9):
            loc = [(i,j) if direction==0 else (j,i) for j in range(9)]
            for z in units:
                count = 0
                while all(not top[h][j]%z for h,j in loc):
                    for h,j in loc:
                        q = a.bound(top[h][j]//z)
                        assert a.pmul(q,z)==top[h][j]
                        top[h][j]=q
                    count += 1
                if count:
                    scales.append([direction,i,str(z),count])
    leading,terms = det(a,c,top)
    for z in units:
        count = 0
        while not leading%z:
            q = a.bound(leading//z)
            assert a.pmul(q,z)==leading
            leading=q
            count += 1
        if count:
            scales.append([2,0,str(z),count])
    leading = primitive(a,leading)
    assert leading.degrees() == (0,5,0,0,1)
    # Modular nonzero witnesses in an actual residue field of K, with clear
    # rational denominators and enough samples for the proven degree bounds.
    p,kr = 65537,4079
    assert (kr*kr+2*kr-1)%p==0
    params = [7,11,13,17,kr]

    def uni(G,var):
        coeffs = [0]*(int(G.degrees()[var])+1)
        for m,q in G.to_dict().items():
            v = int(q.numerator)*pow(int(q.denominator),-1,p)
            for j,e in enumerate(m):
                if j!=var:
                    v = v*pow(params[j],int(e),p)%p
            coeffs[m[var]]=(coeffs[m[var]]+v)%p
        return nmod_poly(coeffs,p)

    def interp(ids,var,d):
        mat = [[uni(G,var) for G in M[i]] for i in ids]
        vals = [int(nmod_mat([[int(g(t)) for g in row] for row in mat],p).det()) for t in range(d+1)]
        f = nmod_poly([],p)
        binomial = nmod_poly([1],p)
        for j in range(d+1):
            f += vals[0]*binomial
            vals = [(v-u)%p for u,v in zip(vals,vals[1:])]
            binomial *= nmod_poly([-j,1],p)*pow(j+1,-1,p)
        return f

    p1,p2 = interp(ROW1,3,dl1),interp(ROW2,3,dl2)
    assert int(p1.degree())==dl1 and int(p2.degree())==dl2
    u = nmod_poly([0,0,1],p)*uni(J,3)**2
    v1,rem1 = divmod(p1,u)
    v2,rem2 = divmod(p2,u)
    assert not rem1 and not rem2
    resell = int(v1.resultant(v2))
    assert resell==34859
    s_bound = degree(M,ROW1,1)
    ps = interp(ROW1,1,s_bound)
    lead = uni(leading,1)
    assert lead.degree()==5
    res_s = int(lead.resultant(ps))
    assert res_s==62408
    assert time.monotonic()-start<120
    signal.alarm(0)
    pins = [BASE, 'code/verify_first_I_qplus_parent_dimension_two.py',
            'code/first_I_diagonal_qplus_r1_h0_finite_two_phase.py',
            'code/first_I_diagonal_A_zero_V_zero_global_two_annihilators.py']
    return {'pinned_sha256':{s:hashlib.sha256((ROOT/s).read_bytes()).hexdigest() for s in pins},
            'generic_divisorial_jets':jets,'ell_degree_bounds':[dl1,dl2],
            'ell16_unit_scale_exponents':scales,'ell16_remaining_primitive_L5_s':str(leading),
            'leading_determinant_all_layer_terms':terms,'mod_prime':p,'actual_k_reduction':kr,
            'residual_ell_pair_resultant':resell,'L5_and_s_minor_resultant':res_s,
            's_minor_degree_bound_and_actual_residue_degree':[s_bound,int(ps.degree())],
            'parent_image_dimension_at_most_two':True,'maxbits':a.maxbits,'products':a.products}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generate',action='store_true')
    args = parser.parse_args()
    result = certify()
    if args.generate:
        write_new_archive(ROOT/CERT,result)
    else:
        assert result == archive(CERT)
    print('PASS general qplus parent image codimension >=2 with two generic boundary jets')
