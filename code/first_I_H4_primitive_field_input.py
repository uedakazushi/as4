#!/usr/bin/env python3
"""Curve pseudo-remainder preconditioning,with all old native caps unchanged."""
import hashlib,itertools,json,math,time
from flint import fmpq,fmpq_poly,fmpz_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_pencil_boundary_field import Field,SOURCE
from first_I_H4_kernel_integer import export

def prepare(curve=15,scratch=None,export_native=True,write_full=True):
    start=time.monotonic();scratch=scratch or ROOT/f'work/first_I_H4_primitive_field_F{curve}';scratch.mkdir(parents=True,exist_ok=True)
    if write_full:assert not(scratch/'integer_sources.json').exists(),'do not repeat completed new input stage'
    inp=archive('research_inputs/first_I_H4_kernel_preconditioning_discovery.json.gz');profile=inp['normalized_source_profile'];rec=next(r for r in archive('research_inputs/first_I_pencil_gate_intersections.json')['records']if r['gate']=='H4'and r['curve']==curve);f=Field(rec);assert f.B.gcd(f.G).degree()==0;pc=fmpq_mpoly_ctx.get(('k','tau'));k,t=pc.gens();H=fmpq_mpoly(profile['H4'],pc);DT=int(H.degrees()[1]);assert DT==3;L=pc.from_dict({(a,0):c for(a,b),c in H.to_dict().items()if b==3});point=Point(*rec['witness']['reflected_point'],rec['witness']['prime']);point.nonzero(str(L),'H4_tau_lead');m2=[tuple(ix.count(j)for j in range(5))for ix in itertools.combinations_with_replacement(range(5),2)];m4=[tuple(ix.count(j)for j in range(5))for ix in itertools.combinations_with_replacement(range(5),4)];mi={m:i for i,m in enumerate(m4)};pseudo=[]
    def evaluate_record(r):
        point.nonzero(r['parameter_content'],'H4_polynomial_source_content');values={};Dmax=max(int(fmpq_mpoly(s,pc).degrees()[1])for m,s in r['coefficients']);ex=max(0,Dmax-2)
        for mm,text in r['coefficients']:
            old=fmpq_mpoly(text,pc);R=old
            for degree in range(Dmax,2,-1):
                c=pc.from_dict({(a,0):v for(a,b),v in R.to_dict().items()if b==degree});R=L*R-c*t**(degree-3)*H
            assert int(R.degrees()[1])<=2;difference=L**ex*old-R;q,rem=divmod(difference,H);assert not rem and q*H==difference;values[tuple(mm)]=f.homogeneous(str(R),2)[0]
        den=math.lcm(*(int(v.denom())for v in values.values()));integer={m:fmpz_poly(v.numer())*(den//int(v.denom()))for m,v in values.items()};content=math.gcd(*(abs(int(v.content()))for v in integer.values()))or 1;integer={m:v//content for m,v in integer.items()if v};pseudo.append({'label':r['label'],'tau_pseudoreduction_exponent':ex,'tau_B_power':2,'constant_scale':str(fmpq(den,content))});return integer
    Q=[]
    for r in profile['quadrics']:Q.append(evaluate_record(r));print('PRIMITIVE_H4_Q_FIELD',r['label'],'seconds',time.monotonic()-start,flush=True)
    target0=evaluate_record(profile['target']);target={mi[m]:v for m,v in target0.items()};sources=[];layout=[]
    for r,q in zip(profile['quadrics'],Q):
        for shift in m2:sources.append({mi[tuple(a+b for a,b in zip(m,shift))]:v for m,v in q.items()});layout.append({'original_Q':int(r['label'][1:]),'quadratic_monomial':list(shift)})
    bits=max(abs(int(c)).bit_length()for s in sources+[target]for v in s.values()for c in v.coeffs());summary={'status':'NEW_PSEUDOREMAINDER_INTEGER_INPUT_PROFILE','curve':curve,'field_degree':rec['field_degree'],'coefficient_bits':bits,'source_count':len(sources),'source_terms':sum(sum(bool(c)for c in v.coeffs())for s in sources for v in s.values()),'pseudo_scalings':pseudo};(scratch/'profile.json').write_text(json.dumps(summary,indent=2)+'\n');print('PRIMITIVE_H4_INTEGER_HEIGHT',summary,'seconds',time.monotonic()-start,flush=True)
    assert bits<=4096,'unchanged native GMP4096-bit gate;do not raise it'
    data={'status':'EXACT_H4_PRIMITIVE_INTEGER_INPUT_NOT_MEMBERSHIP','curve':curve,'field_polynomial':rec['field_polynomial'],'tau_numerator':rec['tau_numerator'],'tau_denominator':rec['tau_denominator'],'source_layout':layout,'pseudo_scalings':pseudo,'tau_leading_polynomial':str(L),'source_profile_sha256':hashlib.sha256((ROOT/'research_inputs/first_I_H4_kernel_preconditioning_discovery.json.gz').read_bytes()).hexdigest(),'sources':[{str(i):list(map(int,v.coeffs()))for i,v in s.items()}for s in sources],'target':{str(i):list(map(int,v.coeffs()))for i,v in target.items()},'max_coefficient_bits':bits,'witness':rec['witness']};assert time.monotonic()-start<600
    if write_full:(scratch/'integer_sources.json').write_text(json.dumps(data)+'\n')
    if export_native:export(data,scratch)
    return data

if __name__=='__main__':prepare()
