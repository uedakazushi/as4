#!/usr/bin/env python3
"""Original integer field-polynomial input for factored-prime Dixon.

No QQ(k) elimination or large QQ block is resumed.64 prime patterns were
surveyed; the fixed reproducible prime has degrees1,7,9,10,11. Modular
components use at most1000 front pivots and inverse cores<=5000.
"""
import json,math
from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_poly,nmod_poly,nmod_mat
from first_I_tau24_A0_probe import source_data,source_data_substitution,Z
from first_I_reflected_regular_points import ROOT,archive

def export(scratch,pole=None,curve=38,primitive=False):
    metadata=None
    if pole:
        record=next(r for r in archive('research_inputs/first_I_linear_scalar_pole_intersections.json')if r['pole']==pole and r['original_curve']==curve)
        factor=next(f for f in record['factors']if f['degree']>1);g=fmpz_poly(factor['polynomial']);A=fmpz_poly(record['reflected_tau_numerator']);B=fmpz_poly(record['reflected_tau_denominator'])
        sources,target,spec,metadata=source_data_substitution(scratch/'original',A,B);w=factor['single_A0_regularity_witness'];prime=w['prime'];point=w['reflected_point'][0]
    else:
        sources,target,spec=source_data(scratch/'original');pc=fmpq_mpoly_ctx.get(('k','tau'));text=archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][2];co={}
        for (a,b),v in fmpq_mpoly(text,pc).to_dict().items():assert v.denominator==1;co[a]=co.get(a,0)+int(v)*24**b
        g=fmpz_poly([co.get(i,0)for i in range(max(co)+1)]);g//=g.content();assert g.degree()==38;prime,point=1013,516
    if primitive:
        assert pole and metadata
        contents=[]
        for s in sources:
            c=Z
            for v in s.values():c=c.gcd(v)
            if c and g.gcd(c).degree()==0:
                for i in s:s[i]//=c
            else:c=fmpz_poly([1])
            contents.append(list(map(int,c.coeffs())))
        ct=Z
        for v in target.values():ct=ct.gcd(v)
        if ct and g.gcd(ct).degree()==0:
            for i in target:target[i]//=ct
        else:ct=fmpz_poly([1])
        metadata.update(source_unit_contents=contents,target_unit_content=list(map(int,ct.coeffs())),no_parameter_content_divided=False,only_field_units_divided=True)
    M=nmod_mat([[int(s.get(i,Z)(point))%prime for s in sources]for i in range(495)],prime);R,rk=M.rref();cols=[next(j for j in range(M.ncols())if R[i,j])for i in range(rk)]
    aug=nmod_mat([row+[int(target.get(i,Z)(point))%prime]for i,row in enumerate(M.tolist())],prime);assert aug.rank()==rk==466
    N=nmod_mat([[M[i,j]for i in range(495)]for j in cols],prime);RR,nrk=N.rref();assert nrk==rk;rows=[next(j for j in range(495)if RR[i,j])for i in range(rk)]
    p=8387957
    if pole:
        from sympy import prevprime
        trial=2**23;best=None
        for ix in range(64):
            trial=int(prevprime(trial));q=nmod_poly(g.coeffs(),trial)
            if q.degree()!=g.degree():continue
            fs=list(q.factor()[1])
            if any(e!=1 for h,e in fs):continue
            score=max(h.degree()for h,e in fs)
            if best is None or score<best[0]:best=score,trial
            if score<=6:break
        assert best and best[0]*rk<=6000 and best[0]*rk-5000<=1000,('64-prime factor-pattern gate',best)
        p=best[1]
    gg=nmod_poly(g.coeffs(),p);ff=list(gg.factor()[1]);assert all(e==1 for h,e in ff)
    lc=int(gg.leading_coefficient());gg=gg*pow(lc,-1,p);factors=[h for h,e in ff];d=g.degree();CRT=[]
    for h in factors:
        q=gg//h;one,s,t=q.xgcd(h);assert one.degree()==0;E=(q*s*pow(int(one[0]),-1,p))%gg
        for j in range(h.degree()):
            v=(E*nmod_poly([0]*j+[1],p))%gg;CRT.append([int(v[t])for t in range(d)])
    assert len(CRT)==d
    terms=[];rowbound=[0]*495;maxdeg=0
    for j,c in enumerate(cols):
        for i,f in sources[c].items():
            for a,v in enumerate(f.coeffs()):
                v=int(v)
                if v:terms.append((i,j,a,v));rowbound[i]+=abs(v);maxdeg=max(maxdeg,a)
    rhs=[[]for i in range(495)];rhsbound=0
    for i,f in target.items():rhs[i]=list(map(int,f.coeffs()));rhsbound=max(rhsbound,sum(map(abs,rhs[i])))
    mdeg=max(maxdeg+d-1,max((len(v)-1 for v in rhs),default=0));bound=rhsbound+2*p*(max(rowbound)+sum(abs(int(v))for v in g.coeffs()))
    assert bound<(1<<124)and all(abs(v)<1<<110 for i,j,a,v in terms)
    out=scratch/'native';out.mkdir(parents=True,exist_ok=True)
    (out/'header.txt').write_text(f'{p} 495 {rk} {d} {mdeg} 5000 4096 600 {len(terms)} {len(factors)}\n')
    (out/'g.txt').write_text(' '.join(map(str,g.coeffs()))+'\n')
    (out/'rows.txt').write_text(' '.join(map(str,rows))+'\n')
    with(out/'source.txt').open('w')as fp:
        for i,j,a,v in terms:fp.write(f'{i} {j} {a} {v}\n')
    with(out/'rhs.txt').open('w')as fp:
        for row in rhs:fp.write(str(len(row))+' '+' '.join(map(str,row))+'\n')
    with(out/'factors.txt').open('w')as fp:
        for h in factors:fp.write(str(h.degree())+' '+' '.join(str(int(h[j]))for j in range(h.degree()+1))+'\n')
    (out/'crt.txt').write_text('\n'.join(' '.join(map(str,row))for row in CRT)+'\n')
    record={'status':'EXACT_INTEGER_FIELD_INPUT_ONLY_NOT_MEMBERSHIP','field_polynomial':list(map(int,g.coeffs())),'selected_sources':cols,'selected_rows':rows,'prime':p,'factor_degrees':[h.degree()for h in factors],'integer_residual_bound_bits':bound.bit_length(),'source_terms':len(terms),'max_raw_coefficient_bits':max(abs(v).bit_length()for i,j,a,v in terms),'degree_bound':mdeg,'native_caps':{'seconds':600,'digits':4096,'full_component_dimension':6000,'inverse_core_dimension':5000,'front_pivots':1000}}
    if pole:record.update(pole=pole,original_curve=curve,substitution=metadata)
    (scratch/'input.json').write_text(json.dumps(record,indent=2)+'\n');print(record['status'],'terms',len(terms),'boundbits',bound.bit_length(),'factors',record['factor_degrees'],flush=True);return record

if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--pole',choices=['L2','L8','Q2']);ap.add_argument('--curve',type=int,choices=[15,38],default=38);ap.add_argument('--primitive-columns',action='store_true');a=ap.parse_args();export(ROOT/('work/first_I_tau24_finite_padic'if not a.pole else 'work/first_I_'+a.pole+'_padic_'+str(a.curve)),a.pole,a.curve,a.primitive_columns)
