from pathlib import Path
import json,gzip,gc,itertools,time
from flint import fmpq_poly,fmpq,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();den=[]
for w in range(3):
 d=json.loads(gzip.decompress(Path('work/4077_weight'+str(w)+'_M5_literal.json.gz').read_bytes()));D=fmpq_poly([1])
 for r in d['records']:
  a=fmpq_poly([fmpq(c)for c in r['common_denominator_coefficients']]);D*=a//D.gcd(a)
 D/=D[D.degree()];den.append(D);del d;gc.collect();print('WEIGHT_DENOMINATOR',w,D.degree(),flush=True)
J=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'));x,y,t=pc.gens();zero=pc.constant(0);ww=[0,2,2,1,0,1,1,0,2,2,1,0];trans=[]
for i,row in enumerate(J['reflection_T']):
 support=[j for j,ss in enumerate(row)if fmpq_mpoly(ss,pc).compose(zero,zero,t)];assert all(ww[j]==(1-ww[i])%3 for j in support);trans.append(support)
g02=den[0].gcd(den[2]);gall=g02.gcd(den[1]);rep={'scope':'Exact QQ[t] denominator gcd plus exactJweightcharacter; not whole model necessity proof yet','weight_lcm_degrees':[int(D.degree())for D in den],'J_linear_weight_character':1,'J_quadric_weight_action':[2,1,0],'gcd02_coefficients':[str(c)for c in g02.coeffs()],'gcd012_coefficients':[str(c)for c in gall.coeffs()],'gcd02_factors':[str(p)for p,e in g02.factor()[1]],'gcd012_factors':[str(p)for p,e in gall.factor()[1]],'seconds':time.monotonic()-st};Path('work/4090_M5_denominator_comparison.json').write_text(json.dumps(rep,indent=2)+'\n');print('EXACT_J_GCD02',g02.degree(),rep['gcd02_factors'],flush=True);print('EXACT_ALL3_GCD',gall.degree(),rep['gcd012_factors'],flush=True)
