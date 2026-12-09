from pathlib import Path
import json,gzip,time
from flint import fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();pc=fmpq_mpoly_ctx.get(('k','tau','unused'))
def parse(t):
 p=fmpq_mpoly(t,pc);assert all(e[1:]==(0,0)for e in p.monoms());dd={int(e[0]):c for e,c in p.to_dict().items()};return fmpq_poly([dd.get(j,0)for j in range(max(dd,default=-1)+1)])
reports=[]
for prefix,nt in [('6209_tau2_initial_integer_positive',3),('6231_tau2_nine_integer_positive',3),('6241_tau2_six_integer_positive',1)]:
 for a in range(nt):
  obj=json.load(gzip.open('work/'+prefix+'.target'+str(a)+'.literal.json.gz','rt'));D=parse(obj['common_denominator']);g=D;nchecked=0
  for text in obj['cleared_residual_source_numerators']:
   nchecked+=1;g=g.gcd(parse(text))
   if g.degree()==0:break
  r={'prefix':prefix,'target':a,'Ddegree':D.degree(),'all_coefficient_common_gcd_degree':g.degree(),'numerators_examined':nchecked,'exact_polynomial_gcd':list(map(str,g.coeffs()))};reports.append(r);print({k:v for k,v in r.items()if k!='exact_polynomial_gcd'},'seconds',time.monotonic()-st,flush=True)
Path('work/6272_integer_witness_common_polynomial_gcd_diagnostic.json').write_text(json.dumps(reports,indent=2)+'\n')
