#!/usr/bin/env python3
"""Finite discovery of the two new quartic-frame determinant intersections."""
import hashlib,json,math,signal,time
from flint import fmpz_mpoly,fmpz_mpoly_ctx,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive

def run(scratch_name='work/first_I_C4_resultants'):
    start=time.monotonic();scratch=ROOT/scratch_name;scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'resultants.json').exists(),'do not rerun unchanged completed discovery stage'
    def expired(signum,frame):raise TimeoutError('600-second four-resultant stage budget')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);ctx=fmpz_mpoly_ctx.get(('k','tau'));det=archive('research_inputs/first_I_quartic_frame_determinant.json');records=[]
    for factor in det['residual_factorization']['factors']:
        H=fmpz_mpoly(factor['polynomial'],ctx);label='C4H27'if tuple(H.degrees())==(27,17)else'C4H2';assert tuple(H.degrees())in[(27,17),(2,1)]
        for curve in[15,38]:
            F=fmpz_mpoly(archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][[15,38].index(curve)+1],ctx);dk=int(F.degrees()[0]);F=ctx.from_dict({(dk-int(a),int(b)):c for(a,b),c in F.to_dict().items()});rr=F.resultant(H,'tau');assert all(not b for a,b in rr.to_dict());R=fmpz_poly([int(rr.to_dict().get((i,0),0))for i in range(int(rr.degrees()[0])+1)]);content,fs=R.factor();assert int(content)*math.prod((g**e for g,e in fs),start=fmpz_poly([1]))==R
            rec={'label':label,'curve':curve,'F_reflected':str(F),'H':str(H),'resultant':list(map(int,R.coeffs())),'content':str(content),'factors':[{'polynomial':list(map(int,g.coeffs())),'degree':g.degree(),'exponent':int(e)}for g,e in fs]};records.append(rec);(scratch/f'{label}_F{curve}.json').write_text(json.dumps(rec,indent=2)+'\n');print('C4_EXACT_RESULTANT',label,curve,'degree',R.degree(),'factors',[(g.degree(),int(e))for g,e in fs],'seconds',time.monotonic()-start,flush=True)
    assert time.monotonic()-start<600;signal.alarm(0);r={'status':'FOUR_EXACT_C4_RESULTANTS_NOT_CLOSED_CLASSIFICATION','records':records,'source_sha256':hashlib.sha256((ROOT/'research_inputs/first_I_quartic_frame_determinant.json').read_bytes()).hexdigest()};(scratch/'resultants.json').write_text(json.dumps(r,indent=2)+'\n');return r

if __name__=='__main__':run()
