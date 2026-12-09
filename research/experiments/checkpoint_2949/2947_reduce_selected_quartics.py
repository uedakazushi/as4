from pathlib import Path
import json,time,sys,sympy as s
from flint import fmpq_mpoly,fmpq_mpoly_ctx
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));oldctx=nn['context'];ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(j)for j in range(12)]+['xi','eta']),ordering='deglex');g=ctx.gens();parent=json.loads(Path('work/2936_compact5_priority_QQ_Buchberger.json').read_text());selection=json.loads(Path('work/2940_selected_new_quartic_basis.json').read_text());cubic=json.loads(Path('work/2897_exact_quadratic_parameter_Pf_lifts.json').read_text());reducers=[];descriptors=[];seen=set()
for kind,polys in [('cubic',[fmpq_mpoly(r['divided_equation'],ctx)for r in cubic['nonzero_chart_equations']]),('Pf',[ctx.from_dict(p.to_dict())for ix,p in nn['sources']])]:
 for i,p in enumerate(polys):
  ep=int(min(m[-1]for m in p.to_dict()));p=p//g[-1]**ep;lc=p.leading_coefficient();p=p/lc
  if str(p)in seen:continue
  seen.add(str(p));reducers.append(p);descriptors.append([kind,i,ep,str(lc)])
order=sorted(range(len(reducers)),key=lambda i:(reducers[i].total_degree(),len(reducers[i])));out=[]
for rec in selection['selected']:
 i=rec['equation_index'];raw=fmpq_mpoly(parent['nonzero_chart_equations'][i]['divided_equation'],ctx);p=raw;trace=[]
 for pass_no in range(2):
  changes=0
  for k in order:
   q,r=divmod(p,reducers[k])
   if q:p=r;trace.append([k,str(q)]);changes+=1
   if len(p)>20000:break
  if not changes or len(p)>20000:break
 answer=raw-sum((fmpq_mpoly(q,ctx)*reducers[k]for k,q in trace),ctx.constant(0));assert answer==p;assert p;ep=int(min(m[-1]for m in p.to_dict()));p=p//g[-1]**ep;lc=p.leading_coefficient();p=p/lc;out.append({'equation_index':i,'removed_eta_power':ep,'removed_rational_leading_coefficient':str(lc),'division_trace':trace,'reduced_equation':str(p),'terms':len(p)});print('EXACT_QQ_REDUCED_NECESSARY_QUARTIC',i,len(raw),len(p),int(raw.total_degree()),int(p.total_degree()),len(trace),time.monotonic()-start,flush=True)
 Path('work/2947_reduce_selected_quartics.json').write_text(json.dumps({'status':'EXACT_QQ_REMAINDERS_MOD_PROVED_CUBIC_AND_ORIGINAL_PF_NECESSITIES','reducer_descriptors':descriptors,'equations':out,'seconds':time.monotonic()-start},indent=2)+'\n')
