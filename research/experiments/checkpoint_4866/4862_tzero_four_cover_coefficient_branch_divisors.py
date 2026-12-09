from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('h','x','y'));h,x,y=ctx.gens();C=h**3-y*h*h+x*h-1;R4=h**4-4*h**3*y+3*h*h*y*y-6*h+2*y;F6=8*h**6-8*h**5*y+h**4*y*y+40*h**3-6*h*h*y+1
pair=fmpq_mpoly_ctx.get(('x','y'));xx,yy=pair.gens();X=fmpq_poly([0,1]);records={}
for name,poly in [('first_quadratic_ramification',R4),('f_zero_symmetry',F6)]:
 res=C.resultant(poly,'h');assert all(not ex[0]for ex in res.to_dict());res=pair.from_dict({(int(ex[1]),int(ex[2])):co for ex,co in res.to_dict().items()});co,fs=res.factor();diagonal=fmpq_poly([])
 for (a,b),q in res.to_dict().items():diagonal+=q*X**int(a+b)
 dc,df=diagonal.factor();records[name]={'exact_resultant':str(res),'factorization':{'content':str(co),'factors':[{'polynomial':str(f),'multiplicity':int(e)}for f,e in fs]},'diagonal_factorization':{'content':str(dc),'factors':[{'coefficients':[str(c)for c in f.coeffs()],'multiplicity':int(e)}for f,e in df]}}
report={'status':'PASS_EXACT_PLANE_RESULTANTS_OF_CONSTRUCTED_FOUR_COVER_BRANCH_MARKERS_NOT_CLOSED_AS_PROOF','records':records,'closed_AS_sufficiency_exhaustion_or_branch_completeness_proved':False,'seconds':time.monotonic()-st};Path('work/4862_tzero_coefficient_branch_divisor_resultants.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
for name,r in records.items():print(name,r['factorization'],r['diagonal_factorization'],flush=True)
