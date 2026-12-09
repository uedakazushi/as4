from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();d=json.load(open('work/5870_double_surface_conditional_model.json'));cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));records=[]
for j,text in enumerate(d['quadrics']+[d['P']]):
 p=fmpq_mpoly(text,cx);coef,fac=p.factor();rec={'index':j,'scalar':str(coef),'factors':[{'polynomial':str(q),'multiplicity':int(e),'w_total_degree':int(max(sum(ex[:9])for ex in q.monoms())),'terms':len(q)}for q,e in fac]};records.append(rec);Path('work/5879_factor_conditional_double_quadrics.json').write_text(json.dumps({'status':'EXACT_FACTOR_DISCOVERY_NOT_ORIGINAL_EXHAUSTION','records':records,'seconds':time.monotonic()-st},indent=2)+'\n');print('EXACT_CONDITIONAL_FACTOR',j,[(r['w_total_degree'],r['multiplicity'],r['terms'])for r in rec['factors']],'seconds',time.monotonic()-st,flush=True)
