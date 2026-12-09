from pathlib import Path
import json,time,sys,itertools,sympy as s
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2861_adapted_zero_chart_kernel.json').read_text());N0=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);records=[]
for proved in [[1,4,7]]:
 keep=[k for k in range(11)if k not in proved];N=N0.extract(range(66),keep);nn=native_pfaffians(N,(xi,eta),(eta,));P=nn['SS'];ctx=nn['context'];vars=[s.Symbol('h'+str(k))for k in keep]+[xi,eta];quotients=[];seen=set()
 for ix,poly in nn['sources']:
  if not poly:continue
  q,r=divmod(poly,P)
  if not r:
   if not q:continue
   power=int(min(m[-1]for m in q.to_dict()));q=q//ctx.gens()[-1]**power;q=q/q.leading_coefficient()
   if str(q)in seen:continue
   seen.add(str(q))
   expr=s.Poly.from_dict({m:s.Rational(str(c))for m,c in q.to_dict().items()},vars,domain=s.QQ).as_expr();quotients.append({'indices':list(ix),'quotient':str(s.factor(expr))});print('EXACT_ORIGINAL_PF_DIVIDED_BY_P',proved,list(ix),s.factor(expr),flush=True)
 records.append({'assumed_proved_defects':proved,'compact_variable_labels':keep,'quotients':quotients})
Path('work/2879_all_original_Pfaffian_quotients.json').write_text(json.dumps({'status':'EXACT_ORIGINAL_PF_QUOTIENTS_CONDITIONAL_ON_DISPLAYED_DEFECTS','stages':records,'seconds':time.monotonic()-start},indent=2)+'\n')
