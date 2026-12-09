from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_mpoly,nmod_poly
st=time.monotonic();r=json.load(open('work/4783_tzero_exception_invariant_pair.json'));qc=fmpq_mpoly_ctx.get(('s','q'));p=1009;ctx=nmod_mpoly_ctx.get(('s','q'),p)
def cv(s):return ctx.from_dict({tuple(map(int,e)):int(c.numerator)*pow(int(c.denominator),-1,p)%p for e,c in fmpq_mpoly(s,qc).to_dict().items()})
A,B=cv(r['H_invariant']),cv(r['H_reflected_invariant']);print('START_MODULAR_RESULTANT',p,time.monotonic()-st,flush=True);R=A.resultant(B,'q');assert R;degree=int(R.degrees()[0]);co=[0]*(degree+1)
for (a,b),c in R.to_dict().items():assert b==0;co[int(a)]=int(c)
f=nmod_poly(co,p);print('MODULAR_RESULTANT_DEGREE',degree,time.monotonic()-st,flush=True);content,factors=f.factor();report={'status':'GF_ONLY_EXCEPTION_RESULTANT_FACTOR_PROFILE','prime':p,'degree':degree,'factors':[{'degree':int(g.degree()),'multiplicity':int(e),'coefficients':list(map(int,g.coeffs()))} for g,e in factors],'seconds':time.monotonic()-st};Path('work/4787_modular_tzero_exception_resultant.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],[(g['degree'],g['multiplicity']) for g in report['factors']],report['seconds'],flush=True)
