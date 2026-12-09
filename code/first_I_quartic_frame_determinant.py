#!/usr/bin/env python3
"""Bounded exact4x4 determinant,with fixed-factor content preconditioning.

Its residual factorization identifies a remaining closed gate; no AS
conclusion is inferred from a finite evaluation or unfinished factorization.
"""
import argparse,hashlib,json,math,signal,time
from flint import fmpz_mpoly,fmpz_mpoly_ctx,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point
from exact_parameter_fraction import RF,PC as ZCTX
import first_I_factored_parameter_fraction as base
from first_I_valuation_parameter_fraction import VF,power

def run(scratch_name='work/first_I_quartic_frame_determinant'):
    start=time.monotonic();scratch=ROOT/scratch_name;scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'determinant_complete.json').exists(),'do not repeat unchanged completed determinant stage'
    def expired(signum,frame):raise TimeoutError('600-second quartic-frame determinant/factorization budget')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    spec=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion.json');literalpath=spec['archive_sources'][7]['archive'];literal=archive(literalpath);base.initialize(archive('research_inputs/first_I_A0_scalar_factors.json')['factors'],screen=True);A=[];raw=[]
    for i,r in enumerate(literal['completed_relations']):
        row=[];rawrow=[]
        for j,enc in enumerate(r['quartic_coefficients']):
            if isinstance(enc,dict):n,d=enc['n'],enc['d']
            else:n,d=enc
            old=RF(fmpz_mpoly(n,ZCTX),fmpz_mpoly(d,ZCTX),False);rawrow.append(old);v=VF.from_old(old);row.append(v);print('C4_ENTRY',i,j,'core_degrees',v.num.degrees(),'core_terms',len(v.num.to_dict()),'seconds',time.monotonic()-start,flush=True)
        A.append(row);raw.append(rawrow)
    ex=[0]*19
    for i in range(4):
        mv=[min(c.valuations[f]for c in A[i]if c)for f in range(19)];ex=[a+b for a,b in zip(ex,mv)]
        A[i]=[VF(c.num,[a-b for a,b in zip(c.valuations,mv)],False)for c in A[i]]
    for j in range(4):
        mv=[min(A[i][j].valuations[f]for i in range(4)if A[i][j])for f in range(19)];ex=[a+b for a,b in zip(ex,mv)]
        for i in range(4):c=A[i][j];A[i][j]=VF(c.num,[a-b for a,b in zip(c.valuations,mv)],False)
    M=[]
    for row in A:
        rr=[]
        for c in row:
            n,d=c.pair();assert d==base.PC.constant(1);rr.append(n)
        M.append(rr)
    print('PRECONDITIONED4X4',[(f.degrees(),len(f.to_dict()))for row in M for f in row],'seconds',time.monotonic()-start,flush=True)
    previous=base.PC.constant(1);sign=1
    for k in range(3):
        if not M[k][k]:
            at=next(i for i in range(k+1,4)if M[i][k]);M[k],M[at]=M[at],M[k];sign=-sign
        pivot=M[k][k]
        for i in range(k+1,4):
            for j in range(k+1,4):
                value=pivot*M[i][j]-M[i][k]*M[k][j];q,r=divmod(value,previous);assert not r and q*previous==value;M[i][j]=q
            M[i][k]=base.PC.constant(0)
        previous=pivot;print('EXACT4X4_BAREISS_STEP',k,'seconds',time.monotonic()-start,flush=True)
    determinant=sign*M[3][3];assert determinant
    # Remove all remaining known factors by exact division before factoring
    # the genuinely new residual polynomial.
    removed=[]
    for i,f in enumerate(base.FACTORS):
        e=0
        while True:
            q,r=divmod(determinant,f)
            if r:break
            determinant=q;e+=1;ex[i]+=1
        removed.append(e)
    dd=determinant.to_dict();clear=math.lcm(*(int(c.denominator)for c in dd.values()));integers={e:int(c*clear)for e,c in dd.items()};content=math.gcd(*(abs(c)for c in integers.values()));zctx=fmpz_mpoly_ctx.get(('k','tau'));residual=zctx.from_dict({e:c//content for e,c in integers.items()});constant=base.fmpq_mpoly(str(content)+'/'+str(clear),base.PC)
    if residual.leading_coefficient()<0:residual=-residual;constant=-constant
    p=Point(8,9);direct=nmod_mat([[int(c.num(8,9))%p.p*pow(int(c.den(8,9))%p.p,-1,p.p)%p.p for c in row]for row in raw],p.p);value=p.scalar(str(constant))*p.scalar(str(residual))%p.p
    for f,e in zip(base.FACTORS,ex):value=value*pow(p.nonzero(str(f),'C4_known_factor'),e,p.p)%p.p
    assert value==int(direct.det())and value
    report={'status':'EXACT_C4_DETERMINANT_RESIDUAL_FACTORIZATION_PENDING','known_factor_exponents':ex,'additional_known_factors_removed':removed,'rational_constant':str(constant),'primitive_residual':str(residual),'residual_degrees':list(map(int,residual.degrees())),'residual_terms':len(residual.to_dict()),'finite_point_crosscheck':{'prime':p.p,'point':[8,9],'determinant':value},'literal_source_sha256':hashlib.sha256((ROOT/literalpath).read_bytes()).hexdigest(),'warning':'No AS exclusion from this determinant alone.'}
    (scratch/'determinant_complete.json').write_text(json.dumps(report,indent=2)+'\n');print('EXACT_DETERMINANT_RESIDUAL',report['residual_degrees'],report['residual_terms'],'seconds',time.monotonic()-start,flush=True)
    c,fs=residual.factor();product=zctx.constant(int(c))
    for f,e in fs:product=product*f**e
    assert product==residual;report.update(status='EXACT_C4_DETERMINANT_AND_FULL_RESIDUAL_FACTORIZATION',residual_factorization={'content':str(c),'factors':[{'polynomial':str(f),'exponent':int(e),'degrees':list(map(int,f.degrees()))}for f,e in fs]});(scratch/'factorization_complete.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();fixed=ROOT/'research_inputs/first_I_quartic_frame_determinant.json'
    if a.generate:
        assert not fixed.exists(),'do not replace fixed determinant input';r=json.loads((ROOT/'work/first_I_quartic_frame_determinant/factorization_complete.json').read_text());assert r['status']=='EXACT_C4_DETERMINANT_AND_FULL_RESIDUAL_FACTORIZATION';fixed.write_text(json.dumps(r,indent=2)+'\n');print('FROZEN_EXACT_C4_DETERMINANT')
    else:
        r=run('work/first_I_quartic_frame_determinant_verify_'+str(time.time_ns()));assert r==archive(str(fixed.relative_to(ROOT))),'C4 determinant replay mismatch';print('PASS_EXACT_C4_DETERMINANT_FIXED_REPLAY')
