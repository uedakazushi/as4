from pathlib import Path
import json,time,sympy as s,sys,itertools
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));g=nn['context'].gens();P=nn['SS'];vars=list(s.symbols('z0:12'))+[xi,eta];qrecords=[];high=[];seen=set();values={}
def expr(poly):return s.Poly.from_dict({m:s.Rational(str(c))for m,c in poly.to_dict().items()},vars,domain=s.QQ).as_expr()
for ix,poly in nn['sources']:
 if not poly:continue
 val=int(min(m[11]for m in poly.to_dict()));values[val]=values.get(val,0)+1
 if val>=2:
  quotient=poly//g[11]**val;ee=int(min(m[-1]for m in quotient.to_dict()));quotient=quotient//g[-1]**ee;record={'indices':list(ix),'u11_valuation':val,'eta_unit_factor':ee,'normalized_polynomial':str(expr(quotient))};high.append(record)
 q,r=divmod(poly,P)
 if not r and q:
  ee=int(min(m[-1]for m in q.to_dict()));q=q//g[-1]**ee;q=q/q.leading_coefficient();key=str(q)
  if key in seen:continue
  seen.add(key);co=s.factor(expr(q));qrecords.append({'indices':list(ix),'normalized_quotient':str(co)});print('FULL_ORIGINAL_CANDIDATE_PF_P_LINEAR_QUOTIENT',list(ix),co,flush=True)
print('FULL_REDUCED_V11_PF_VALUATIONS',values,'HIGH_COUNT',len(high),time.monotonic()-start,flush=True)
for row in high:
 if row['u11_valuation']>=3:print('HIGH_V11_LINEAR_PF',row,flush=True)
Path('work/2888_nonzero_Pf_structure.json').write_text(json.dumps({'status':'EXACT_FULL_ORIGINAL_NONZERO_KERNEL_PF_STRUCTURE','valuations':values,'high_valuation_Pfs':high,'Pf_over_P_linear_quotients':qrecords,'seconds':time.monotonic()-start},indent=2)+'\n')
