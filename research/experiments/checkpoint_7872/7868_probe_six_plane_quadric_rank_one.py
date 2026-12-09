from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();d=json.load(open('work/7868_generic_six_plane_source_Q_diagnostic.json'));ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k','tau'));pc=fmpq_mpoly_ctx.get(('k','tau'));Q=[fmpq_mpoly(s,ctx)for s in d['nonzero_Q_forms']];lead=max(tuple(e[:6])for e in Q[0].monoms())
def coefficient(q,mon):
 p={}
 for e,c in q.to_dict().items():
  if tuple(e[:6])==mon:p[tuple(e[6:])]=c
 return pc.from_dict(p)
def embed(c):return ctx.from_dict({(0,)*6+tuple(e):v for e,v in c.to_dict().items()})
a=coefficient(Q[0],lead);records=[]
for i,q in enumerate(Q):
 b=coefficient(q,lead);r=embed(a)*q-embed(b)*Q[0];records.append({'index':i,'same_fraction_field_line_as_first':not bool(r),'reference_coefficient':str(b),'cross_residual_terms':len(r)})
r={'status':'EXACT_GENERIC_G6_QUADRIC_FRACTION_FIELD_RANK_ONE_PROBE_ONLY','reference_V_monomial':list(map(int,lead)),'reference_coefficient':str(a),'all15_proportional':all(x['same_fraction_field_line_as_first']for x in records),'records':records,'first_form':str(Q[0]),'seconds':time.monotonic()-st,'scope':'Cross-products only. No source annihilator, Pfaffian vanishing, row deletion or AS theorem claimed.'};Path('work/7868_generic_six_plane_quadric_proportionality_diagnostic.json').write_text(json.dumps(r,indent=2)+'\n');print('G6_Q_RANK_ONE',r['all15_proportional'],r['seconds']);print('first',r['first_form'][:1800])
