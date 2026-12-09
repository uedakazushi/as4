#!/usr/bin/env python3
"""A different affine coefficient chart,S=1,from the original two conics.

600s/2GiB,internal Groebner120s;all native degree/bit/update gates retained.
The new variables are(U,V),not the old(S,U).Every basis relation has an
explicit positive combination of the original two conics.
"""
import itertools,json,resource,signal,time
import sympy as sp
from first_I_reflected_regular_points import ROOT
from first_I_hi_projective_conics import compute as projective
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from first_I_hi_native_quotient import Arithmetic,gaussian_poly,determinant,solve,encode_field,encode_polynomial


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=projective();T,U,V=sp.symbols('T U V');B=GaussianMultivariateFunctionField(T);one,zero=B.one,B.zero
    conics=[{tuple(row['monomial'][1:]):gaussian_poly(B,row['coefficient'])for row in table}for table in r['conics_monomial_coefficient_tables']];expr=[sum(B.to_sympy(c)*U**m[0]*V**m[1]for m,c in q.items())for q in conics];signal.alarm(120);G=sp.groebner(expr,U,V,order='grevlex',domain=sp.QQ_I.frac_field(T));signal.alarm(max(1,int(600-(time.monotonic()-start))));api=Arithmetic(B,[{tuple(m):B(c)for m,c in g.terms()}for g in G.polys]);std=api.standard_monomials();assert len(std)==4
    mons=[tuple(m[1:])for m in r['cubic_rows']];columns=[api.multiply(q,{m:one})for q in conics for m in[(1,0),(0,1),(0,0)]];M=[[column.get(m,zero)for column in columns]for m in mons];selected=r['selected_exact_minors'][0]['original_rows'];positive=[];weights=[]
    for g in api.basis:
        target=[g.get(m,zero)for m in mons];w=solve(B,[M[j]for j in selected],[target[j]for j in selected]);assert all(sum((c*a for c,a in zip(row,w)),zero)==b for row,b in zip(M,target));ws=[{m:w[k+j]for j,m in enumerate([(1,0),(0,1),(0,0)])if w[k+j]}for k in[0,3]];assert api.sum(api.multiply(q,a)for q,a in zip(conics,ws))==g;weights.append(ws);positive.append(list(map(encode_field,w)))
    assert all(not api.normal_form(q)[0]for q in conics)
    for j,k in itertools.combinations(range(len(api.basis)),2):
        ma,mb=api.leads[j],api.leads[k];lc=tuple(max(a,b)for a,b in zip(ma,mb));a={tuple(x-y for x,y in zip(lc,ma)):one/api.basis[j][ma]};b={tuple(x-y for x,y in zip(lc,mb)):one/api.basis[k][mb]};assert not api.normal_form(api.sub(api.multiply(a,api.basis[j]),api.multiply(b,api.basis[k])))[0]
    bezout=zero
    # Both conic column triples are cyclically permuted,with positive sign.
    for rec in r['selected_exact_minors']:
        d=determinant(B,[M[j]for j in rec['original_rows']]);assert d==gaussian_poly(B,rec['determinant_coefficients']);bezout+=d*gaussian_poly(B,rec['Bezout_weight_coefficients'])
    assert bezout==B(T**4*(T-4));signal.alarm(0);print('HI_S_CHART_NATIVE_POSITIVE_ORDER','standard',std,'seconds',time.monotonic()-start,flush=True);return {'status':'HI_S_CHART_NATIVE_POSITIVE_ORDER','original_conic_tables':r['conics_monomial_coefficient_tables'],'new_variable_meaning':['U/S','V/S'],'generic_native_Groebner_basis':list(map(encode_polynomial,api.basis)),'generic_standard_monomials':std,'all_original_positive_Groebner_memberships':positive,'positive_weights':[[encode_polynomial(a)for a in ws]for ws in weights],'all_source_and_S_pair_products_exact':True,'original_projective_cubic_minor_Bezout_replayed':True,'limits':['No AS assertion on this alternate chart yet.']}


if __name__=='__main__':
    r=compute();p=ROOT/'work/first_I_hi_S_chart_native_order.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')
