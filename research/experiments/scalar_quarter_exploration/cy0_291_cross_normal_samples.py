import json,sys,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
u=s.symbols('u:12');C=s.Matrix(json.load(open('certificates/scalar_quarter_edge_matrix_component_complete_certificate.json'))['C']);D=s.diag(*([1]*5+[s.I]*6));a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c,a*d,b*c,b*d,c*d]),*K);out=[]
for name,vals in [('cross1_rank2',[1,1,0,1,0,1,0,-1,0,-1,0,0]),('cross1_rank1',[0,1,1,1,-1,1,1,0,0,0,-s.Rational(1,2),s.Rational(1,2)])]:
 B=(D*C.subs(dict(zip(u,vals)),simultaneous=True)*D).applyfunc(s.expand);F=Z*B;dm=DomainMatrix.from_Matrix(F.T).convert_to(s.QQ_I);R=dm.rref()[0].to_Matrix()[:6,:].T;T=s.kronecker_product(s.eye(4),R).row_join(s.kronecker_product(R,s.eye(4)));rank=len(DomainMatrix.from_Matrix(T).convert_to(s.QQ_I).rref()[1]);print(name,'A3',64-rank,flush=True)
 for col in range(6):print({str(Y[j//4])+str(Y[j%4]):str(R[j,col])for j in range(16)if R[j,col]},flush=True)
 out.append({'name':name,'coefficients':list(map(str,vals)),'B':B.tolist(),'R':R.tolist(),'A3':64-rank})
Path('work/291_cross_normal_samples.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
