from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();d=json.load(open('work/5018_third_component_degree2_filtration_verified.json'));ctx=fmpq_mpoly_ctx.get(('u',));one=ctx.constant(1);zero=ctx.constant(0);rows={};records=[]
for label,row in d['pair_left_kernels'].items():
 leaves=[]
 def walk(v):
  if isinstance(v,dict):leaves.append(v)
  else:
   for item in v:walk(item)
 walk(row);D=one
 for v in leaves:
  pp=fmpq_mpoly(v['den'],ctx);D=D*(pp//D.gcd(pp))
 G=zero
 for v in leaves:
  den=fmpq_mpoly(v['den'],ctx);scale=D//den
  for key in ['real','imag']:
   num=fmpq_mpoly(v[key],ctx)*scale
   if num:G=num if not G else G.gcd(num)
 assert G;G=G/G.leading_coefficient()
 def normalize(v):
  if isinstance(v,dict):
   scale=D//fmpq_mpoly(v['den'],ctx);r=fmpq_mpoly(v['real'],ctx)*scale;i=fmpq_mpoly(v['imag'],ctx)*scale;assert not r%G and not i%G
   return {'real':str(r//G),'imag':str(i//G),'den':'1'}
  return[normalize(item)for item in v]
 new=normalize(row);rows[label]=new;records.append({'label':label,'cleared_common_den_degree':int(D.total_degree()),'removed_rational_content_degree':int(G.total_degree()),'raw_json_bytes':len(json.dumps(row)),'polynomial_primitive_json_bytes':len(json.dumps(new)),'common_den':str(D),'removed_content':str(G)});print('EXACT_PRIMITIVE_QQ_U_PAIR_KERNEL',label,records[-1]['cleared_common_den_degree'],records[-1]['removed_rational_content_degree'],records[-1]['raw_json_bytes'],records[-1]['polynomial_primitive_json_bytes'],time.monotonic()-st,flush=True)
Path('work/5028_third_pair_polynomial_primitive_kernels.json').write_text(json.dumps({'status':'PASS_EXACT_RATIONAL_CONTENT_REMOVAL_ONLY_NOT_FULL_AS_EXCEPTION_CLASSIFICATION','pair_left_kernels':rows,'records':records,'seconds':time.monotonic()-st},indent=2)+'\n')
