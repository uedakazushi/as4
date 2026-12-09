from pathlib import Path
import json,itertools,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();d=json.load(open('work/5900_conditional_parameter_module.json'));pc=fmpq_mpoly_ctx.get(('k','tau'));Z=pc.constant(0);L=[[fmpq_mpoly(c,pc)for c in row['linear_coefficients']]for row in d['targets']];out=[];g=Z
for cols in itertools.combinations(range(9),3):
 det=sum(((-1)**sum(perm[i]>perm[j]for i in range(3)for j in range(i+1,3))*L[0][cols[perm[0]]]*L[1][cols[perm[1]]]*L[2][cols[perm[2]]]for perm in itertools.permutations(range(3))),Z)
 if not det:continue
 g=g.gcd(det);co,fac=det.factor();out.append({'columns':list(cols),'determinant':str(det),'factors':[{'poly':str(p),'multiplicity':int(e),'degrees':list(map(int,p.degrees()))}for p,e in fac],'terms':len(det),'total_degree':int(det.total_degree()),'tau_degree':int(det.degrees()[1])})
out.sort(key=lambda r:(r['tau_degree'],r['terms'],r['total_degree']));report={'status':'EXACT_PILOT_LINEAR_MINORS_ONLY_NOT_ORIGINAL_NECESSITY','all_minors_gcd':str(g),'records':out,'seconds':time.monotonic()-st};Path('work/5905_pilot_linear_minors.json').write_text(json.dumps(report,indent=2)+'\n');print('GCD',g,'seconds',report['seconds']);print(json.dumps(out[:6],indent=2),flush=True)
