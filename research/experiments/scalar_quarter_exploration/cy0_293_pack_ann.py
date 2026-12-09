import json,sympy as s
from pathlib import Path
x=s.symbols('x');FF=s.QQ.frac_field(x).field;W=[[FF.zero]*13 for _ in range(165)];DD=[FF.ring.one for _ in range(13)]
for line in open('work/293_additive_ann_witness.txt'):
 a,b,c=line.rstrip().split('|');q=FF.from_expr(s.sympify(c.replace('^','**')));a,b=int(a)-1,int(b)-1;W[a][b]=q;DD[b]=DD[b].lcm(q.denom)
common=FF.ring.one
for d in DD:common=common.lcm(d)
print('COMMON_DENOMINATOR',s.factor(common.as_expr()),flush=True)
for j,d in enumerate(DD):print(j,s.factor(d.as_expr()),flush=True)
WW=[[str((q*FF(common)).as_expr())for q in row]for row in W]
Path('work/293_additive_ann_polynomial_witness.json').write_text(json.dumps({'multiplier':str(common.as_expr()),'labels':json.load(open('work/293_additive_lift_labels.json')),'witness':WW},indent=2)+'\n')
