#!/usr/bin/env python3
"""Direct RAW number-field columns, cleared by rational CONSTANTS only.

This is input preparation, not membership or AS exclusion. Degree<=64;
the calling bounded driver must enforce its wall-time and integer gates.
"""
import argparse,json,math,time
from pathlib import Path
from flint import fmpz_poly,fmpq
from first_I_reflected_regular_points import ROOT,archive
from first_I_field_source_replay import data

def prepare_integer(scratch,pole='C1',curve=15):
    started=time.monotonic();r=next(r for r in archive('research_inputs/first_I_quadratic_scalar_pole_norms.json')if r['pole']==pole and r['original_curve']==curve)
    f=next(f for f in r['factors']if f['degree']>3);g=fmpz_poly(f['polynomial']);assert g.degree()<=64,'field-degree64 input gate'
    r0,r1=map(fmpz_poly,r['F_theta_remainder']);a=fmpz_poly(r['a']);A=-r0;B=a*r1
    S,T,spec,tau=data(scratch/'raw',g,A,B)
    def clear(dd):
        D=math.lcm(*(int(q.denom())for q in dd.values()));C=0;nums={}
        for i,q in dd.items():
            v=fmpz_poly(q.numer())*(D//int(q.denom()));nums[i]=v;C=math.gcd(C,abs(int(v.content())))
        if not C:C=1
        return {i:v//C for i,v in nums.items()if v},str(fmpq(D,C))
    ss=[];scales=[]
    for s in S:
        v,c=clear(s);ss.append(v);scales.append(c)
    tt,tc=clear(T);maxbits=max(abs(int(v)).bit_length()for s in ss for q in s.values()for v in q.coeffs());terms=sum(sum(bool(v)for v in q.coeffs())for s in ss for q in s.values())
    result={'status':'DIRECT_FIELD_INTEGER_INPUT_ONLY_NOT_A_PROOF','pole':pole,'original_curve':curve,'field_polynomial':f['polynomial'],'tau_numerator':list(map(int,A.coeffs())),'tau_denominator':list(map(int,B.coeffs())),'source_scales':scales,'target_scale':tc,'max_coefficient_bits':maxbits,'source_terms':terms,'sources':[{str(i):list(map(int,q.coeffs()))for i,q in s.items()}for s in ss],'target':{str(i):list(map(int,q.coeffs()))for i,q in tt.items()}}
    scratch.mkdir(parents=True,exist_ok=True);(scratch/'integer_sources.json').write_text(json.dumps(result)+'\n');print('DIRECT_FIELD_INTEGER_INPUT',pole,curve,'degree',g.degree(),'bits',maxbits,'terms',terms,'seconds',time.monotonic()-started,flush=True);return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--pole',choices=['C1','C2'],default='C1');ap.add_argument('--curve',type=int,choices=[15,38],default=15);a=ap.parse_args();prepare_integer(ROOT/('work/first_I_'+a.pole+'_integer_F'+str(a.curve)),a.pole,a.curve)
