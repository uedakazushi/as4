import json,itertools,sympy as s,time
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
import sys
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
j=next(r for r in json.load(open('work/286_adapted_small_supports.json'))if r['case']=='triangle');C=s.Matrix(j['C']);u=s.symbols('u:10');t=s.symbols('t');a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c-a*b,a*d,b*c-a*b,b*d,c*d]),*K);D=s.diag(*([1]*5+[s.I]*6));branches=[('A',[t,-t,t,2,0,0,2,2,0,1]),('B',[t,-t,t,2*t+2,0,0,-2,2,0,1]),('C',[-t,4-t,t,-2,0,0,-2,-2,0,1]),('B_inf',[1,-1,1,2,0,0,0,0,0,0])];out=[]
for name,vals in branches:
 BB=(D*C.subs(dict(zip(u,vals)),simultaneous=True)*D).applyfunc(s.expand);H=[s.factor(s.sympify(h).subs(dict(zip(u,vals)),simultaneous=True))for h in j['H']];print(name,'H',H,flush=True);records=[]
 for tv in ([0,1,2,3,-1]if name!='B_inf'else[0]):
  CC=BB.subs(t,tv);rr=DomainMatrix.from_Matrix(CC.applyfunc(s.expand)).convert_to(s.QQ_I);piv=list(rr.rref()[1]);R=Z*CC[:,piv];M=s.kronecker_product(s.eye(4),R).row_join(s.kronecker_product(R,s.eye(4)));rank=len(DomainMatrix.from_Matrix(M.applyfunc(s.expand)).convert_to(s.QQ_I).rref()[1]);sym=len(DomainMatrix.from_Matrix(CC[:5,:].applyfunc(s.expand)).convert_to(s.QQ_I).rref()[1]);print(name,tv,'rankB',len(piv),'Sym',sym,'A3',64-rank,flush=True);records.append({'t':tv,'rankB':len(piv),'symmetric_dimension':sym,'A3':64-rank})
 out.append({'case':name,'coefficient_vector':list(map(str,vals)),'B':BB.tolist(),'H':list(map(str,H)),'samples':records});Path('work/287_triangle_branches.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
