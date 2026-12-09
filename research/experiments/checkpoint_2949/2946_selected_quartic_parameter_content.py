from pathlib import Path
import json,time
from flint import fmpq_mpoly,fmpq_mpoly_ctx
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(j)for j in range(12)]+['xi','eta']),ordering='lex');pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');parent=json.loads(Path('work/2936_compact5_priority_QQ_Buchberger.json').read_text());selection=json.loads(Path('work/2940_selected_new_quartic_basis.json').read_text());out=[]
for rec in selection['selected']:
 i=rec['equation_index'];p=fmpq_mpoly(parent['nonzero_chart_equations'][i]['divided_equation'],ctx);groups={}
 for m,c in p.to_dict().items():groups.setdefault(m[:12],{})[m[-2:]]=c
 co=None
 for dd in groups.values():
  q=pc.from_dict(dd);co=q if co is None else co.gcd(q)
  if co.total_degree()==0:break
 co=co/co.leading_coefficient();embed=ctx.from_dict({(0,)*12+m:c for m,c in co.to_dict().items()});primitive=p//embed;out.append({'equation_index':i,'parameter_content':str(co),'primitive_equation':str(primitive),'primitive_terms':len(primitive)});print('SELECTED_QUARTIC_PARAMETER_CONTENT',i,str(co),len(p),len(primitive),time.monotonic()-st,flush=True)
Path('work/2946_selected_quartic_parameter_content.json').write_text(json.dumps({'status':'EXACT_QQ_PARAMETER_CONTENT_DECOMPOSITIONS_ONLY_NO_GLOBAL_CANCELLATION','equations':out,'seconds':time.monotonic()-st},indent=2)+'\n')
