from pathlib import Path
import json,time,sys,sympy as s
from flint import fmpq_mpoly
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();parent=json.loads(Path('work/2936_compact5_priority_QQ_Buchberger.json').read_text());out=[];P=nn['SS'];ep=int(min(m[-1]for m in P.to_dict()));P=P//g[-1]**ep
for i,rec in enumerate(parent['nonzero_chart_equations']):
 if rec['compact_degree']!=4:continue
 p=fmpq_mpoly(rec['divided_equation'],ctx);qq,rr=divmod(p,P)
 if not rr:out.append({'equation_index':i,'linear_quotient':str(qq)});print('EXACT_QUARTIC_P_LINEAR_QUOTIENT',i,str(qq),flush=True)
Path('work/2939_dynamic_quartic_P_linear_quotients.json').write_text(json.dumps({'status':'EXACT_NATIVE_QQ_DIVISION_ONLY','quartic_count':sum(r['compact_degree']==4 for r in parent['nonzero_chart_equations']),'P_eta_removed':ep,'P_divisible_equations':out},indent=2)+'\n');print('P_LINEAR_QUOTIENT_PROBE_DONE',len(out),flush=True)
