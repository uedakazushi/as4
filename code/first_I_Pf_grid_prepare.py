#!/usr/bin/env python3
"""Prepare a finite coefficient ansatz; its degrees/denominators are conjectural.

Only a later ALL62-row QQ[k,tau] identity may establish membership.
"""
import argparse,hashlib,json,math,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_Pf_quotient_inputs import load_columns,NAMES

def prepare(primitive=False):
    start=time.monotonic();scratch=ROOT/('work/first_I_Pf_grid_primitive_coefficient_discovery'if primitive else'work/first_I_Pf_grid_coefficient_discovery');scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'grid_input.txt').exists(),'do not overwrite bounded discovery input'
    columns,hashes=load_columns();ctx=fmpq_mpoly_ctx.get(('k','tau'));k,t=ctx.gens();mons=sorted({tuple(m)for r in columns.values()for m,c in r['remainder']});assert len(mons)==62
    rows=archive('research_inputs/first_I_Pf_quotient_univariate_discovery.json.gz')['records'][0]['selected_rows'];assert len(rows)==33;lookup={name:{tuple(m):c for m,c in columns[name]['remainder']}for name in NAMES};polys=[];valuations=[]
    for row in rows:
        for name in NAMES:
            c=lookup[name].get(mons[row]);polys.append(fmpq_mpoly(c['factor_free_rational_coefficient_core'],ctx)if c else ctx.constant(0));valuations.append(c['signed_fixed_factor_valuations']if c else[0]*19)
    polys.extend(fmpq_mpoly(r['polynomial'],ctx)for r in archive('research_inputs/first_I_A0_scalar_factors.json')['factors']);spec=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion.json');D=fmpq_mpoly(archive(spec['archive_sources'][5]['archive'])['common_denominator'],ctx)
    D0=polys[33*35+18];D1=D*(k-1)**3*(k*t-4)*((k+1)**2*t-16*k)**2
    def primitive_part(f):
        dd=f.to_dict();clear=math.lcm(*(int(c.denominator)for c in dd.values()));integers={e:int(c*clear)for e,c in dd.items()};content=math.gcd(*(abs(c)for c in integers.values()));return ctx.from_dict({e:c//content for e,c in integers.items()})
    if primitive:D0,D1=map(primitive_part,[D0,D1])
    polys.extend([D0,D1]);assert len(polys)==33*35+19+2
    with(scratch/'grid_input.txt').open('w')as out:
        out.write(f'33 2 19 76 32 {len(polys)}\n')
        for poly in polys:
            terms=poly.to_dict();den=math.lcm(*(int(c.denominator)for c in terms.values()));dk,dt=map(int,poly.degrees());dk=max(dk,0);dt=max(dt,0);assert dk<=100 and dt<=64;out.write(f'{dk} {dt} {len(terms)} {den}\n')
            for(a,b),c in terms.items():out.write(f'{a} {b} {int(c*den)}\n')
        for v in valuations:out.write(' '.join(map(str,v))+'\n')
    assert time.monotonic()-start<120,'120-second coefficient-input preparation gate'
    r={'status':'FINITE_PARAMETER_COEFFICIENT_ANSATZ_NOT_PROOF','selected_rows':rows,'grid_shape':[76,32],'candidate_denominators':[str(D0),str(D1)],'coefficient_order':'source index,then extra0/1;within polynomial k exponent times32+tau exponent',
       'column_file_sha256':hashes,'primitive_integer_target_denominators':primitive,'input_sha256':hashlib.sha256((scratch/'grid_input.txt').read_bytes()).hexdigest(),'limits':{'each_prime_seconds':120,'whole_discovery_seconds':600},'warning':'Denominator and degree choices are discovery guesses. Check all62 rows in characteristic zero before any adoption.'}
    (scratch/'input_metadata.json').write_text(json.dumps(r,indent=2)+'\n');print('COEFFICIENT_ANSATZ_INPUT',len(polys),'bytes',(scratch/'grid_input.txt').stat().st_size,'seconds',time.monotonic()-start,flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--primitive-denominators',action='store_true');a=ap.parse_args();prepare(a.primitive_denominators)
