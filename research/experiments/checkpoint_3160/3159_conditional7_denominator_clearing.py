from pathlib import Path
import json,sys,time
sys.path.insert(0,'code')
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(11))+('hh','xi','eta'),ordering='lex');g=ctx.gens();L,zero,one,decode=make_DLC_Laurent_space(ctx);F=[g[-2]**2-4*g[-1],g[-1]-g[-2]+1,9*g[-1]-2*g[-2]**2-g[-2]+1];report=json.loads(Path('work/3157_conditional7_QQ_lift.json').read_text());sources=[L(fmpq_mpoly(p,ctx))for p in report['source_polynomials']];targets=[L(fmpq_mpoly(p,ctx))for p in report['target_polynomials']];cleared=[];unique={}
def monic(p):return p/p.leading_coefficient()
for j,rr in enumerate(report['weights']):
 residual=[];H=ctx.constant(1)
 for r in rr:
  d=fmpq_mpoly(r['denominator'],ctx);p=L(d).p
  for f in F:
   while p.total_degree()>0:
    q,rem=divmod(p,f)
    if rem:break
    p=q
  p=monic(p);residual.append(p);gg=H.gcd(p);H=monic((H//gg)*p)
 answer=zero;weights=[]
 for r,h in zip(rr,residual):
  mult,rem=divmod(H,h);assert not rem;d=fmpq_mpoly(r['denominator'],ctx);unitpart,rem=divmod(d,h);assert not rem;assert L(unitpart).unit();num=mult*fmpq_mpoly(r['numerator'],ctx);w=L(num)*L(unitpart).inverse_unit();weights.append([r['source'],w.encode()]);answer=answer+w*sources[r['source']]
 assert not(answer-L(H)*targets[j]);key=str(H);unique[key]=H;cleared.append({'target':j,'multiplier':str(H),'multiplier_degree':int(H.total_degree()),'weights':weights});print('FULL_QQ_CLEARED_COND7_IDENTITY_PASS',j,'Hdegree',H.total_degree(),'Hterms',len(H),time.monotonic()-start,flush=True)
meta={'status':'ALL_FOUR_NATIVE_QQ_CONDITIONAL7_CLEARED_IDENTITIES_PASS_NO_DIVISION_BY_H','identities':cleared,'source_polynomials':report['source_polynomials'],'target_polynomials':report['target_polynomials'],'seconds':time.monotonic()-start};Path('work/3159_conditional7_cleared_identities.json').write_text(json.dumps(meta,indent=2)+'\n')
for k,p in enumerate(unique.values()):
 try:
  co,fac=p.factor();small=[{'degree':int(q.total_degree()),'terms':len(q),'power':int(n),'polynomial':str(q)}for q,n in fac];Path('work/3159_cond7_H_factors_'+str(k)+'.json').write_text(json.dumps(small,indent=2)+'\n');print('H_FACTORS',[(a['degree'],a['terms'],a['power'],a['polynomial'][:200])for a in small],flush=True)
 except Exception as e:print('FACTOR_DIAGNOSTIC_FAILED',type(e).__name__,flush=True)
