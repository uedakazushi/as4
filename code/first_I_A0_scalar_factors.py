#!/usr/bin/env python3
"""Exact factor inventory of173 actual A0 scalars; not a complete bad-locus theorem."""
import hashlib,json,math
from pathlib import Path
from flint import fmpz_mpoly_ctx,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive,generate
from first_I_double_cubic_generic_exclusion import Division

def compute(scratch):
    specpath='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion.json';s=archive(specpath);G=archive(s['archive_sources'][4]['archive']);L=archive(s['archive_sources'][7]['archive']);W=archive(s['archive_sources'][5]['archive']);e=Division(G);qc=fmpq_mpoly_ctx.get(('k','tau'));ic=fmpz_mpoly_ctx.get(('k','tau'));values=[]
    for i,pp in enumerate(G['generators']):
        p={tuple(m):c for m,c in pp};values.append(('Glead'+str(i),p[max(p,key=e.key)]))
    for i,r in enumerate(L['completed_relations']):
        for j,c in enumerate(r['quartic_coefficients']):values.append(('Cden'+str(i)+'_'+str(j),c['d']if isinstance(c,dict)else c[1]))
        for j,shift,c in r['lower_generator_coefficients']:values.append(('lowerden'+str(i)+'_'+str(j),c['d']if isinstance(c,dict)else c[1]))
    values.append(('PfD',W['common_denominator']));factors=[];ids={};bindings=[]
    def integer(text):
        q=fmpq_mpoly(text,qc);lcd=math.lcm(*(int(c.denominator)for c in q.coeffs()));return ic.from_dict({e:int(c*lcd)for e,c in q.to_dict().items()}),lcd
    for label,text in values:
        f,lcd=integer(text);cc,ff=f.factor();reconstructed=ic.constant(cc);used=[]
        for g,power in ff:
            reconstructed*=g**power;key=str(g)
            if key not in ids:ids[key]=len(factors);factors.append({'polynomial':key,'bidegree':list(map(int,g.degrees())),'uses':[]})
            i=ids[key];factors[i]['uses'].append(label);used.append([i,int(power)])
        assert reconstructed==f
        bindings.append({'label':label,'raw_scalar_sha256':hashlib.sha256(text.encode()).hexdigest(),'rational_constant_clear':lcd,'integer_factor':str(cc),'factors':used})
    units=generate(scratch/'units')['S21_factors'];support=[integer(u)[0]for u in units]
    for item in factors:
        f=integer(item['polynomial'])[0];item['S21_unit']=any(not g%f for g in support)
    assert len(values)==173 and len(factors)==19
    pinpaths=[specpath]+[s['archive_sources'][i]['archive']for i in [4,5,7]]
    return {'status':'EXACT173_A0_SCALARS_FACTOR_INTO19_PRIMITIVE_FACTORS','factors':factors,'scalar_bindings':bindings,'pinned_sources':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pinpaths},'limits':['Not the full bad locus: C4 determinant, original Q-rank minors, pencil Sylvester and primitive marker/Q contents are separate gates.','H=(k+5)tau-6k+6 is already an S21 unit, not a residual boundary.','The remaining scalar poles are not excluded by this inventory.']}

if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--write-input',action='store_true');a=ap.parse_args();p=ROOT/'research_inputs/first_I_A0_scalar_factors.json';r=compute(ROOT/'work/first_I_A0_scalar_factors')
    if a.write_input:p.write_text(json.dumps(r,indent=2)+'\n')
    else:assert r==archive(str(p.relative_to(ROOT)))
    print(r['status'])
