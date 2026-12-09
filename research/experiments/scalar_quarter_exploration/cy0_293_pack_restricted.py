import sympy as s,json
from pathlib import Path
x=s.symbols('x');FF=s.QQ.frac_field(x).field;out=[]
for case,n in [(1,2),(2,3)]:
 W=[[FF.zero]*n for _ in range(165)];D=FF.ring.one
 for line in open(f'work/293_restricted_witness{case}.txt'):
  a,b,c=line.rstrip().split('|');q=FF.from_expr(s.sympify(c.replace('^','**')));W[int(a)-1][int(b)-1]=q;D=D.lcm(q.denom)
 print(case,'DENOMINATOR',s.factor(D.as_expr()),flush=True);out.append({'case':case,'multiplier':str(D.as_expr()),'witness':[[str((q*FF(D)).as_expr())for q in row]for row in W]})
Path('work/293_restricted_polynomial_witness.json').write_text(json.dumps(out,indent=2)+'\n')
