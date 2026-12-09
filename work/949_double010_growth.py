import sys,json
from itertools import product
import sympy as s
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'double3_lambda010');v=D['symbols'];A,B=s.symbols('A B');cases=[('nzero',{4:-2,5:1,7:-1,9:1},s.QQ_I),('n_v1_nonzero',{0:4,1:1,2:1,3:6,4:-2,5:-1,6:-1,7:-2,9:3,10:-s.Rational(1,2),11:4,12:-s.Rational(3,2),13:1,14:1},s.QQ_I)]
for eps in(1,-1):
 t=2+eps*2*s.I;cases.append(('n_v1zero_'+str(eps),{4:A*t/4,5:A*(4-t)/8,7:2-t,9:t,13:1,14:B},s.QQ_I.frac_field(A,B)))
reports=[]
for name,values,K in cases:
 C=D['matrix'].subs({a:values.get(j,0)for j,a in enumerate(v)}).applyfunc(s.expand);CD=DomainMatrix.from_Matrix(C).convert_to(K);SS=CD.extract(list(range(6)),list(range(6)));print(name,'SSDET',K.to_sympy(SS.det()),flush=True)
 assert SS.det()!=0 and(CD.extract(list(range(6,12)),list(range(6,12)))-CD.extract(list(range(6,12)),list(range(6)))*SS.inv()*CD.extract(list(range(6)),list(range(6,12)))).is_zero_matrix
 R=(D['frame']*C[:,:6]).applyfunc(s.expand);M=s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R));rank=DomainMatrix.from_Matrix(M).convert_to(K).rank();print(name,'CUBIC_RANK',rank,flush=True);reports.append({'case':name,'rank':rank,'values':{str(j):str(co)for j,co in values.items()}})
print('WEIGHTS',[(j,D['weights'][j])for j in(1,4,5,9,13,14)],flush=True)
open('work/949_double010_growth_report.json','w').write(json.dumps(reports,indent=2)+'\n')
