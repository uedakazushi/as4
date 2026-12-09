import json,time,sys
from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq_mpoly
name=sys.argv[1]if len(sys.argv)>1 else'finite_generic';data=json.loads(Path('work/1434_lambda3_onezero_global_'+name+'_data.json').read_text());params=['r','ell']if name=='finite_generic'else['r'];free=json.loads(Path('work/1430_lambda3_onezero_'+name+'_data.json').read_text())['free'];ctx=fmpq_mpoly_ctx.get(params+free,ordering='lex');Q=[fmpq_mpoly(q.replace('**','^'),ctx)for q in data['constraints']];P=fmpq_mpoly(data['Pnum'].replace('**','^'),ctx);base=fmpq_mpoly(data['localization'],ctx);start=time.monotonic();co,facts=P.factor();print('ONEZERO_P_FACTORS',name,str(co),[(str(q),e)for q,e in facts],'SECONDS',time.monotonic()-start,flush=True);known=P*base;out=[];divisors=[]
for j,q in enumerate(Q):
 orig=q;removed=ctx.constant(1)
 while True:
  g=q.gcd(known)
  if g.total_degree()==0:break
  assert q%g==0;q=q//g;removed*=g
 assert q*removed==orig;out.append(q);divisors.append(str(removed));print('ONEZERO_SOURCE_COLON',j,'DEG',orig.total_degree(),q.total_degree(),'TERMS',len(orig),len(q),flush=True)
Path('work/1443_lambda3_onezero_'+name+'_Pfactor_colon_report.json').write_text(json.dumps({'scope':'ExactQQnecessaryconstraintdivisiononlybynonzerobaseorPfaffianfactors;allparameterbasesincluded','variables':params+free,'constraints':list(map(str,out)),'removed_divisors':divisors,'P_factors':[[str(q),e]for q,e in facts],'P_coefficient':str(co),'base':str(base)},indent=2)+'\n')
