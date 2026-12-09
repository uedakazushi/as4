import json,sympy as s
from sympy.polys.matrices import DomainMatrix
from pathlib import Path
x,y=s.symbols('x y');data={r['case']:r for r in json.load(open('work/277_four_points_fast.json'))};out=[]
for name,sub in [('cycle',{x:s.Rational(1,2)}),('five',{x:1}),('five',{x:2}),('six',{x:1}),('six',{y:2-x}),('six',{x:1,y:1})]:
 L=s.Matrix(data[name]['small_linear_system']).subs(sub);D=DomainMatrix.from_Matrix(L).to_field();rr,piv=D.rref();rows=D.extract(range(12),piv).transpose().rref()[1];minor=s.factor(D.domain.to_sympy(D.extract(rows,piv).det()));N=D.nullspace().to_Matrix();print(name,sub,'rank',len(piv),'minor',minor,flush=True);out.append({'case':name,'substitution':str(sub),'rank':len(piv),'minor':str(minor),'pivot_rows':rows,'pivot_columns':piv,'kernel':[list(map(str,row))for row in N.tolist()]})
Path('work/277_kernel_boundaries.json').write_text(json.dumps(out,indent=2)+'\n')
