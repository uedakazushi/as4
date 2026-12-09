import json,sys,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
p,q,r,h=s.symbols('p q r h');a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c-a*b,a*d,b*c,b*d,c*d]),*K);out=[]
for j in json.load(open('work/288_adjacent_branches.json')):
 B=s.Matrix(j['B']);F=(Z*B).T.applyfunc(s.expand);R,piv=DomainMatrix.from_Matrix(F).convert_to(s.QQ_I.frac_field(p,q,r,h)).rref();R=R.to_Matrix()[:len(piv),:];print(j['case'],'pivots',piv,flush=True)
 for row in R.tolist():print([str(s.factor(v))for v in row],flush=True)
 out.append({'case':j['case'],'R_rows':R.tolist(),'pivots':piv});Path('work/288_adjacent_relations.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
