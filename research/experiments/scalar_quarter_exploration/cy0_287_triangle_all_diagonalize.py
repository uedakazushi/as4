import json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
T=s.symbols('t');out=[]
for rec in json.load(open('work/287_triangle_relations.json')):
 R=s.Matrix(rec['R_rows']);R3=R[[0,1,3],:];rd=R[[2,4,5],:];F=s.zeros(3)
 for col in range(3):
  assert rd[col,4*col+3]==1
  for row in range(3):F[row,col]=-rd[col,12+row]
 print(rec['case'],'phi',F,flush=True);minus=(F+s.I*s.eye(3)).nullspace();plus=(F-s.I*s.eye(3)).nullspace();assert len(minus)==2 and len(plus)==1
 G=s.Matrix.hstack(*minus,*plus);G4=s.diag(G,s.ones(1));N=(s.kronecker_product(G4.inv(),G4.inv())*R3.T).T.applyfunc(s.cancel);RR,piv=DomainMatrix.from_Matrix(N).convert_to(s.QQ_I.frac_field(T)).rref();RR=RR.to_Matrix();print('G',G,'R',[[str(s.factor(v))for v in row]for row in RR.tolist()],flush=True);out.append({'case':rec['case'],'phi':F.tolist(),'G':G.tolist(),'R3_rows':RR.tolist()});Path('work/287_triangle_all_diagonalize.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
