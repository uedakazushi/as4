from pathlib import Path
import json,time,sys,sympy as s
from flint import fmpq_mpoly
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();parent=json.loads(Path('work/2925_zero_Pf_factor_linear_syzygies.json').read_text());out=[]
for rec in parent['nonzero_chart_equations']:
 p=fmpq_mpoly(rec['divided_equation'],ctx);qq,rr=divmod(p,nn['SS']);co,ff=p.factor();r={'P_divisible':not rr,'P_quotient':str(qq)if not rr else None,'factors':[[str(a),int(e)]for a,e in ff]};out.append(r);print('NEW_QUARTIC_FACTOR_STRUCTURE',r['P_divisible'],[(int(max(sum(m[:12])for m in a.to_dict())),len(a),int(e))for a,e in ff],flush=True)
Path('work/2926_new_quartic_probe.json').write_text(json.dumps({'status':'EXACT_QQ_FACTOR_AND_P_DIVISION_CHECK','quartics':out},indent=2)+'\n')
