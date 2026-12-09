import sys,json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
T=s.symbols('t');a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c-a*b,a*d,b*c-a*b,b*d,c*d]),*K);field=s.QQ_I.frac_field(T);out=[]
for j in json.load(open('work/287_triangle_branches.json')):
 B=s.Matrix(j['B']);F=Z*B;D=DomainMatrix.from_Matrix(F.T.applyfunc(s.expand)).convert_to(field);R,piv=D.rref();R=R.to_Matrix()[:len(piv),:];print(j['case'],'pivots',piv,flush=True)
 for row in R.tolist():print([str(s.factor(v))for v in row],flush=True)
 out.append({'case':j['case'],'R_rows':R.tolist(),'pivots':piv});Path('work/287_triangle_relations.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
