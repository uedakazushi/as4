#!/usr/bin/env python3
"""S=1 coefficient order with fresh original Pfaffian/source memberships.

600s/2GiB;native bivariate8,parameter100/40000bit/million-update gates.
No AS conclusion or closed exceptional-fiber conclusion is made here.
"""
import functools,itertools,json,signal,tempfile,time
import sympy as sp
from first_I_reflected_regular_points import ROOT
from first_I_hi_S_chart_native_order import compute as order
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from first_I_hi_quartic_coefficient_algebra import decode_basis,decode_field
from first_I_hi_native_quotient import Arithmetic,encode_polynomial,gaussian_poly
from first_I_hi_homogeneous_top_frame import linear_frame
from first_I_h1_homogeneous_top_frame import tensor
from first_I_simple_xy_one_source import source_data
from pathlib import Path


def compute():
    start=time.monotonic();r=order();signal.alarm(max(1,int(600-(time.monotonic()-start))));T=sp.Symbol('T');B=GaussianMultivariateFunctionField(T);api=Arithmetic(B,decode_basis(B,r['generic_native_Groebner_basis']));conics=[{tuple(row['monomial'][1:]):gaussian_poly(B,row['coefficient'])for row in tab}for tab in r['original_conic_tables']];weights=[[{tuple(m):decode_field(B,c)for m,c in q}for q in ws]for ws in r['positive_weights']]
    p,ps,pu=linear_frame(B);C0,W0,R0=tensor(B,p);Cs,Ws,Rs=tensor(B,[a+b for a,b in zip(p,ps)]);Cu,Wu,Ru=tensor(B,[a+b for a,b in zip(p,pu)]);CP=[[{m:c for m,c in[((0,0),b-a),((1,0),c-a),((0,1),a)]if c}for a,b,c in zip(ar,br,cr)]for ar,br,cr in zip(C0,Cs,Cu)]
    @functools.lru_cache(None)
    def pf(ix):
        if not ix:return api.constant(1)
        return api.sum(api.scale(api.multiply(CP[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])),(-1 if j%2==0 else 1))for j in range(1,len(ix)))
    def positive(polynomial):
        rem,ws=api.normal_form(polynomial);assert not rem;direct=[api.sum(api.multiply(w,row[j])for w,row in zip(ws,weights))for j in range(2)];assert api.sum(api.multiply(q,w)for q,w in zip(conics,direct))==polynomial;return list(map(encode_polynomial,direct))
    pfs=[]
    for a,b in itertools.combinations(range(6,12),2):pfs.append({'extra_indices':[a,b],'positive_two_conic_weights':positive(pf(tuple(range(6))+(a,b)))})
    tops=[{m:c for m,c in[((0,0),b),((1,0),c),((0,1),a)]if c}for a,b,c in zip(p,ps,pu)];raw=[]
    with tempfile.TemporaryDirectory(prefix='hi_S_chart_original_',dir=ROOT/'work')as tmp:
        original,targets,spec=source_data(Path(tmp));mons=[tuple(w.count(j)for j in range(12))for w in itertools.combinations_with_replacement(range(12),4)]
        for j in range(15):
            value={}
            for row,poly in original[78*j].items():
                exponents=list(mons[row]);exponents[0]-=2;assert min(exponents)>=0 and sum(exponents)==2;coefficient=B(sum(sp.Rational(str(c))*T**k for k,c in enumerate(poly.coeffs())));term=api.constant(coefficient)
                for top,e in zip(tops,exponents):
                    if e:term=api.multiply(term,api.power(top,e))
                value=api.add(value,term)
            raw.append(positive(value))
    r['all15_original_border_Pf_positive_memberships']=pfs;r['all15_fresh_original_source_quadrics_positive_memberships']=raw;r['status']='HI_S_CHART_ORIGINAL_POSITIVE_GROEBNER_Q_AND_PF_ORDER';signal.alarm(0);print(r['status'],'seconds',time.monotonic()-start,flush=True);return r


if __name__=='__main__':
    r=compute();p=ROOT/'work/first_I_hi_S_chart_original_Pf.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')
