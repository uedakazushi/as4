import json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
T=s.symbols('t');src=json.load(open('work/287_triangle_relations.json'));r=next(j for j in src if j['case']=='A');R=s.Matrix(r['R_rows']);R3=R[[0,1,3],:];G=s.Matrix([[1,0,1],[-1,0,1],[0,1,-1]]);G4=s.diag(G,s.ones(1));new=(s.kronecker_product(G4.inv(),G4.inv())*R3.T).T.applyfunc(s.cancel);D=DomainMatrix.from_Matrix(new).convert_to(s.QQ_I.frac_field(T));Q,p=D.rref();print('G',G,flush=True)
for row in Q.to_Matrix().tolist():print([str(s.factor(v))for v in row],flush=True)
Path('work/287_triangle_diagonalize.json').write_text(json.dumps({'G':G.tolist(),'R3_rows':Q.to_Matrix().tolist(),'pivots':p},indent=2,default=str)+'\n')
