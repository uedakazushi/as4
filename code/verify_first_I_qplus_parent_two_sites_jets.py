#!/usr/bin/env python3
"""Two codimension-two base points of the normalized nine-minor family."""
import argparse
from functools import lru_cache
import hashlib
import resource
import signal
import time

from fixed_certificate_archive import write_new_archive
from first_I_reflected_regular_points import ROOT, archive
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from verify_first_I_qplus_parent_dimension_two import CERT as JETS, BASE

CERT = 'certificates/first_I_qplus_parent_two_sites_jets.json.gz'


def check_point(source, first):
    c = Closed()
    a = c.a
    n,s,r,l,k = a.C.gens()
    cols = source['actual_phase2_monomials']
    assert cols == [[0,0,0,2],[0,0,1,1],[0,1,0,1],[0,1,1,0],[0,2,0,0],
                    [1,0,0,1],[1,0,1,0],[1,1,0,0],[2,0,0,0]]
    M=[]
    for row in source['actual_original_physical_closed_Q']:
        rr=[a.decode(x) for x in row]
        assert all(den == a.o for _,den in rr)
        M.append([val for val,_ in rr])
    cc=lambda G,i,d:coefficient(a,G,i,d)
    mul=a.pmul
    if first:
        den,nn,ln = r,r*r+r+1,a.z
    else:
        den,nn,ln = s*r,r*r+s*s+s*r,-(s-r)*(s-r*r)

    @lru_cache(None)
    def mon(degree,i,j,h,t,q):
        return a.bound(nn**i*ln**t*den**(degree-i-t)*s**j*r**h*k**q)

    def at(G,degree):
        return a.bound(sum((v*mon(degree,*m) for m,v in G.to_dict().items()),a.z))

    J=source['actual_general_J']
    from flint import fmpq_mpoly
    J=fmpq_mpoly(J,a.C)
    assert not at(J,2)
    assert at(J.derivative('l'),2)
    dd=s*(r+1)
    xx=r*(1-s*s)
    v1=[a.z]*9
    v1[3],v1[6]=xx,dd
    v2=[a.z]*9
    v2[4],v2[7],v2[8]=xx*xx,xx*dd,dd*dd

    def dot(U,V):
        return c.red(a.bound(sum((mul(g,h) for g,h in zip(U,V) if g and h),a.z)))

    def normrow(row):
        # All row operations take place in K(s,r) at the generic parent.
        # The quotient and its exact numerator/denominator equality are checked.
        content=a.z
        for entry in row:
            for j in (0,1):
                content=content.gcd(cc(entry,4,j))
                if content and content.is_constant():
                    break
            if content and content.is_constant():
                break
        if not content:
            return row
        scale=next(g.leading_coefficient() for g in row if g)/content.leading_coefficient()
        factor=a.bound(content*scale)
        result=[a.bound((g//content)/scale) for g in row]
        assert [mul(g,factor) for g in result]==row
        return result

    rows=[]
    for rr in M:
        degree=max(i+t for g in rr for i,j,h,t,q in g.to_dict())
        im=[at(g,degree) for g in rr]
        if first:
            rows.append(normrow(im))
            continue
        assert not dot(im,v1) and not dot(im,v2)
        deriv=[]
        for var in ['n','l']:
            direction=[at(g.derivative(var),degree) for g in rr]
            deriv.extend([dot(direction,v1),dot(direction,v2)])
        rows.append(normrow([im[j] for j in [0,1,2,3,4,5,7]]+deriv))
    source_terms=sum(len(g) for rr in M for g in rr)
    row_terms=sum(len(g) for rr in rows for g in rr)
    ncols=9 if first else 7
    pivot_steps=[]
    stage_terms=[]
    for i in range(ncols):
        choices=[(len(rows[j][h]),j,h) for j in range(i,len(rows)) for h in range(i,ncols)
                 if rows[j][h]]
        if not choices:
            break
        _,chosen,j=min(choices)
        rows[i],rows[chosen]=rows[chosen],rows[i]
        for row in rows:
            row[i],row[j]=row[j],row[i]
        A=rows[i][i]
        pivot_steps.append([chosen,j,str(A)])
        for z in range(i+1,len(rows)):
            row=rows[z]
            B=row[i]
            if not B:
                continue
            g=A.gcd(B)
            P,Q=a.bound(A//g),a.bound(B//g)
            assert mul(P,g)==A and mul(Q,g)==B
            reduced=[a.z]*(i+1)+[c.red(a.bound(mul(P,row[j])-mul(Q,rows[i][j])))
                                  for j in range(i+1,len(row))]
            rows[z]=normrow(reduced)
        terms=sum(len(q) for row in rows for q in row)+source_terms+row_terms
        assert terms<=100000
        stage_terms.append(terms)
    rank=3 if first else 7
    assert len(pivot_steps)==rank
    assert all(not g for row in rows[rank:] for g in row)
    mon.cache_clear()
    return {'point_n_l_common_denominator':list(map(str,[nn,ln,den])),
            'rank':rank,'original_and_augmented_rank_equal':True,
            'augmented_derivative_columns':0 if first else 4,
            'two_literal_kernel_vectors':[] if first else [list(map(str,w)) for w in [v1,v2]],
            'fraction_free_pivots':pivot_steps,'stage_term_counts':stage_terms,
            'maxbits':a.maxbits,'native_products':a.products}


def compute():
    st=time.monotonic()
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    source=archive(BASE)['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    previous=archive(JETS)
    assert previous['pinned_sha256'][BASE]==hashlib.sha256((ROOT/BASE).read_bytes()).hexdigest()
    ans={name:check_point(source,first) for name,first in [('M_ell',True),('N1_H',False)]}
    assert time.monotonic()-st<120
    signal.alarm(0)
    pins=[BASE,JETS,'code/verify_first_I_qplus_parent_two_sites_jets.py',
          'code/first_I_diagonal_qplus_r1_h0_finite_two_phase.py',
          'code/first_I_diagonal_A_zero_V_zero_global_two_annihilators.py']
    return {'pinned_sha256':{s:hashlib.sha256((ROOT/s).read_bytes()).hexdigest() for s in pins},
            'points':ans,'plane_generic_field':'K(s,r)',
            'original_orders_at_least':[6,4], 'residual_orders_at_least':[2,2]}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generate',action='store_true')
    args=parser.parse_args()
    result=compute()
    if args.generate:
        write_new_archive(ROOT/CERT,result)
    else:
        assert result==archive(CERT)
    print('PASS both generic K(s,r) boundary double points for all normalized 9-minors')
