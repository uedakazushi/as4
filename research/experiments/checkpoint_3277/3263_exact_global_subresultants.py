from pathlib import Path
import json,time,sympy as s
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
start=time.monotonic();pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');xi,eta=s.symbols('xi eta');data=json.loads(Path('work/3257_exact_frame_pair_resultants.json').read_text());reports=[]
for pair in data['pairs']:
 def sp(txt):
  p=fmpq_mpoly(txt,pc);return s.Poly.from_dict({m:s.Rational(str(c))for m,c in p.to_dict().items()},(xi,eta)).as_poly(xi)
 a,b=[sp(pair[k])for k in ['first','second']];print('SUBRESULTANT_START',pair['pair'],a.domain,flush=True);seq=s.subresultants(a,b);print('SUBRESULTANT_DONE',pair['pair'],[(int(q.degree()),int(s.Poly(q.as_expr(),eta,xi).degree(eta)))for q in seq],time.monotonic()-start,flush=True);records=[]
 for q in seq:
  if q.degree()>1:continue
  p=s.Poly(q.as_expr(),xi,eta,domain=s.QQ);native=pc.from_dict({m:fmpq(str(c))for m,c in p.terms()});records.append({'xi_degree':int(q.degree()),'polynomial':str(native)})
 reports.append({'pair':pair['pair'],'linear_and_constant_subresultants':records})
Path('work/3263_exact_global_subresultants.json').write_text(json.dumps({'status':'EXACT_QQ_SUBRESULTANTS_DISCOVERY','pairs':reports,'seconds':time.monotonic()-start},indent=2)+'\n')
