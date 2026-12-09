from pathlib import Path
import sys,json,time
sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly,fmpq
from importlib import import_module
NF=import_module('3258_exact_parameter_numberfield').NumberField;start=time.monotonic();pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');xi,eta=pc.gens();base=xi*eta*(xi**2-4*eta)*(eta-xi+1)*(9*eta-2*xi**2-xi+1);inputdata=json.loads(Path('work/3257_exact_frame_pair_resultants.json').read_text());hs=[fmpq_mpoly(json.loads(Path(p).read_text())['nonunit_multiplier_H'],pc)for p in ['work/3236_frame_40_target_0.json','work/3244_frame83_39_target_0.json','work/3248_frame62_39_target_0.json']];results=[]
subdata=json.loads(Path('work/3263_exact_global_subresultants.json').read_text());linear={p['pair']:fmpq_mpoly(next(q['polynomial']for q in p['linear_and_constant_subresultants']if q['xi_degree']==1),pc)for p in subdata['pairs']}
for pair in inputdata['pairs']:
 a,b=[fmpq_mpoly(pair[k],pc)for k in ['first','second']]
 for index,(text,power)in enumerate(pair['factors']):
  p=fmpq_mpoly(text,pc);d=int(p.degrees()[1]);cs=[fmpq(0)]*(d+1)
  for m,c in p.to_dict().items():assert m[0]==0;cs[int(m[1])]=c
  K=NF(fmpq_poly(cs));pa=K.convert(a);pb=K.convert(b);sg=K.convert(linear[pair['pair']]);g=K.monic(sg)if sg else K.gcd(pa,pb);assert not K.divrem(pa,g)[1]and not K.divrem(pb,g)[1];initial_degree=len(g)-1
  print('NF_PAIR_GCD',pair['pair'],index,'eta_degree',d,'xi_gcd_degree',initial_degree,time.monotonic()-start,flush=True)
  for h in hs:
   if len(g)<=1:break
   g=K.gcd(g,K.convert(h))
  B=K.convert(base)
  while len(g)>1:
   bad=K.gcd(g,B)
   if len(bad)<=1:break
   g,rem=K.divrem(g,bad);assert not rem
  rec={'pair':pair['pair'],'factor_index':index,'eta_minpoly':str(p),'eta_degree':d,'initial_xi_gcd_degree':initial_degree,'allowed_remaining_xi_gcd_degree':len(g)-1,'remaining_xi_gcd_coefficients':K.encode(g)};results.append(rec);Path('work/3267_exact_subresultant_frame_locus_partial.json').write_text(json.dumps({'status':'EXACT_NF_PARTIAL_DISCOVERY','cases':results,'seconds':time.monotonic()-start},indent=2)+'\n');print('NF_FRAME_EXCEPTION_CASE',pair['pair'],index,d,len(g)-1,time.monotonic()-start,flush=True)
Path('work/3267_exact_subresultant_frame_locus.json').write_text(json.dumps({'status':'EXACT_QQ_NUMBERFIELD_PARAMETER_FRAME_LOCUS_DISCOVERY','cases':results,'seconds':time.monotonic()-start},indent=2)+'\n')
