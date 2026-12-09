from pathlib import Path
import sys,json,time
sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly,fmpq
from importlib import import_module
NF=import_module('3258_exact_parameter_numberfield').NumberField;start=time.monotonic();pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');xi,eta=pc.gens();base=xi*eta*(xi**2-4*eta)*(eta-xi+1)*(9*eta-2*xi**2-xi+1);inp=json.loads(Path('work/3257_exact_frame_pair_resultants.json').read_text());sub=json.loads(Path('work/3263_exact_global_subresultants.json').read_text());sr={r['pair']:fmpq_mpoly(next(q['polynomial']for q in r['linear_and_constant_subresultants']if q['xi_degree']==1),pc)for r in sub['pairs']};hs=[fmpq_mpoly(json.loads(Path(p).read_text())['nonunit_multiplier_H'],pc)for p in ['work/3236_frame_40_target_0.json','work/3244_frame83_39_target_0.json','work/3248_frame62_39_target_0.json']];results=[]
def eval_hom(K,p,a,b):
 co=K.convert(p)
 if not co:return K.zero
 ans=co[-1];powb=K.one
 for c in co[-2::-1]:powb=K.mul(powb,b);ans=K.mul(ans,a)+K.mul(c,powb)
 return ans
for pair in inp['pairs']:
 a,b=[fmpq_mpoly(pair[k],pc)for k in ['first','second']]
 for index,(text,power)in enumerate(pair['factors']):
  p=fmpq_mpoly(text,pc);d=int(p.degrees()[1]);cs=[fmpq(0)]*(d+1)
  for m,c in p.to_dict().items():cs[int(m[1])]=c
  K=NF(fmpq_poly(cs));ss=K.convert(sr[pair['pair']])
  if len(ss)!=2:
   results.append({'pair':pair['pair'],'factor_index':index,'degree':d,'status':'DEGENERATE_LINEAR_SUBRESULTANT_REQUIRE_SEPARATE_CHECK'});continue
  s0,s1=ss;assert s1.gcd(K.mod).degree()==0
  assert not eval_hom(K,a,-s0,s1)and not eval_hom(K,b,-s0,s1)
  status='ALL_FRAME_MULTIPLIERS_ZERO'
  for h in hs:
   if eval_hom(K,h,-s0,s1):status='EXCLUDED_BY_A_CHECKED_FRAME_MULTIPLIER';break
  if status=='ALL_FRAME_MULTIPLIERS_ZERO'and not eval_hom(K,base,-s0,s1):status='EXCLUDED_BY_BASE_UNIT_CONDITION'
  rec={'pair':pair['pair'],'factor_index':index,'eta_degree':d,'eta_minpoly':str(p),'status':status,'xi_relation_minus_s0_over_s1':{'minus_s0':[str(c)for c in -s0],'s1':[str(c)for c in s1]},'specialized_first_and_second_both_zero':True};results.append(rec);Path('work/3270_fraction_free_finite_parameter_checks_partial.json').write_text(json.dumps({'status':'EXACT_QQ_FRACTION_FREE_FINITE_PARAMETER_DISCOVERY_PARTIAL','cases':results,'seconds':time.monotonic()-start},indent=2)+'\n');print('FRACTION_FREE_FINITE_CASE',pair['pair'],index,d,status,time.monotonic()-start,flush=True)
Path('work/3270_fraction_free_finite_parameter_checks.json').write_text(json.dumps({'status':'EXACT_QQ_FRACTION_FREE_FINITE_PARAMETER_DISCOVERY','cases':results,'seconds':time.monotonic()-start},indent=2)+'\n')
