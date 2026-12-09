from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly,fmpq
s=time.monotonic();pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');inp=json.loads(Path('work/3263_exact_global_subresultants.json').read_text());out=[]
for pair in inp['pairs']:
 p=fmpq_mpoly(next(r['polynomial']for r in pair['linear_and_constant_subresultants']if r['xi_degree']==1),pc);cs=[]
 for k in [0,1]:
  dd={int(m[1]):c for m,c in p.to_dict().items()if int(m[0])==k};v=[fmpq(0)]*(max(dd)+1)
  for e,c in dd.items():v[e]=c
  cs.append(fmpq_poly(v))
 content=cs[0].gcd(cs[1]);qs=[]
 for c in cs:q,r=divmod(c,content);assert not r;qs.append(q)
 q=pc.from_dict({(k,e):c for k,a in enumerate(qs)for e,c in enumerate(a)if c});q=q/q.leading_coefficient();out.append({'pair':pair['pair'],'original_linear_subresultant_eta_degree':int(p.degrees()[1]),'content_degree':int(content.degree()),'primitive_linear_polynomial':str(q),'primitive_eta_degree':int(q.degrees()[1])});print('PRIMITIVE_LINEAR_RELATION',pair['pair'],out[-1]['original_linear_subresultant_eta_degree'],out[-1]['content_degree'],out[-1]['primitive_eta_degree'],time.monotonic()-s,flush=True)
Path('work/3272_primitive_linear_subresultants.json').write_text(json.dumps({'status':'EXACT_QQ_PRIMITIVE_LINEAR_SUBRESULTANT_DISCOVERY','pairs':out,'seconds':time.monotonic()-s},indent=2)+'\n')
