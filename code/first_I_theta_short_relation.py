#!/usr/bin/env python3
"""Exact Euclidean replacement of ell0+ell1*theta modulo g.

No field changes. Degree shortening makes integral slack fit the original
k-degree160 representation, with a separately verified unit multiplier.
"""
import argparse,json,math,time
from pathlib import Path
from flint import fmpq_poly,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive

def shorten(g,ell0,ell1,degree_bound):
    start=time.monotonic();G=fmpq_poly(g);h,iv,t=fmpq_poly(ell1).xgcd(G);assert h.degree()==0
    theta=(-fmpq_poly(ell0)*iv/h[0])%G
    R0,R1=G,theta;T0,T1=fmpq_poly([]),fmpq_poly([1])
    while R1.degree()>degree_bound:
        q,r=divmod(R0,R1);R0,R1=R1,r;T0,T1=T1,T0-q*T1
        assert time.monotonic()-start<60,'short theta relation60s gate'
    assert R1 and T1 and max(R1.degree(),T1.degree())<=degree_bound
    D=math.lcm(int(R1.denom()),int(T1.denom()));u=-fmpz_poly(R1.numer())*(D//int(R1.denom()));v=fmpz_poly(T1.numer())*(D//int(T1.denom()))
    c=u.gcd(v);assert c.gcd(g).degree()==0;u//=c;v//=c
    assert v.gcd(g).degree()==0 and not(fmpq_poly(u)*fmpq_poly(ell1)-fmpq_poly(v)*fmpq_poly(ell0))%G
    bits=max(abs(int(c)).bit_length()for f in [u,v]for c in f.coeffs());assert bits<=4096
    return u,v,{'status':'EXACT_SAME_THETA_FIELD_RELATION','degree_bound':degree_bound,'degrees':[u.degree(),v.degree()],
        'max_integer_coefficient_bits':bits,'cross_product_divisible_by_g':True,'new_ell1_unit_mod_g':True}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--pole',choices=['C1','C2'],default='C2');ap.add_argument('--curve',choices=[15,38],type=int,default=38);a=ap.parse_args()
    r=next(r for r in archive('research_inputs/first_I_quadratic_scalar_pole_norms.json')if r['pole']==a.pole and r['original_curve']==a.curve)
    g=fmpz_poly(next(f['polynomial']for f in r['factors']if f['degree']>3));u,v,report=shorten(g,*map(fmpz_poly,r['F_theta_remainder']),160-g.degree()+1)
    out=ROOT/('work/theta_short_'+a.pole+'_F'+str(a.curve));out.mkdir(parents=True,exist_ok=True);(out/'report.json').write_text(json.dumps(dict(report,ell0=list(map(int,u.coeffs())),ell1=list(map(int,v.coeffs()))),indent=2)+'\n');print(report,flush=True)
