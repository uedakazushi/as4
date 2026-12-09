import json,sympy as s
from pathlib import Path
from sympy.polys.rings import ring
src=json.load(open('work/292_diagonal_data.json'));y=s.symbols('y');vs=s.symbols(' '.join(src['variables']));R,*_=ring(vs,s.QQ.frac_field(y));FF=R.domain.field;ds=[FF.ring.one,FF.ring.one];W=[[R.zero,R.zero]for _ in src['pfaffians']]
for line in open('work/292_diagonal_witness.txt'):
 a,b,c=line.rstrip().split('|');p=R.from_expr(s.sympify(c.replace('^','**')));b=int(b)-1;W[int(a)-1][b]=p
 for co in p.values():ds[b]=ds[b].lcm(co.denom)
print('DENOMINATORS',[s.factor(d.as_expr())for d in ds],flush=True)
WW=[[str((p*R.domain.from_sympy(ds[b].as_expr())).as_expr())for b,p in enumerate(row)]for row in W]
Path('work/292_diagonal_generic_witness.json').write_text(json.dumps({'variables':src['variables'],'pfaffians':src['pfaffians'],'H':src['H'],'multipliers':list(map(lambda d:str(d.as_expr()),ds)),'powers':[2,2],'witness':WW},indent=2)+'\n')
