import json,sympy as s,sys
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
from poly_det_units import unit_det
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;lam=s.symbols('lam')
for name,U0,Q in [('lambda1',[a*b-c*d,a*d-a*b,a*a-b*d-a*c,d*d-b*d-a*c],[b*b,b*c,c*c,a*b,a*c,b*d]),('lambda_minus1',[a*b-c*d,a*d+a*b,a*a-b*d+a*c,d*d+b*d-a*c],[b*b,b*c,c*c,a*b,a*c,b*d]),('triple',[a*c,d*d,a*a-b*d,a*b-c*d],[b*b,b*c,c*c,a*a,a*b,a*d]),('double_simple',[a*c,a*d-b*d,a*b-c*d,a*a-a*b-d*d],[b*b,b*c,c*c,a*b,a*d,d*d])]:
 print('MODEL',name,flush=True)
 Z=list(map(tensor_quad,U0));QQ=list(map(tensor_quad,Q));omega=K[2]
 def wedge(a,b):return s.kronecker_product(a,b)-s.kronecker_product(b,a)
 B=s.Matrix.hstack(*[wedge(Z[j],Z[k])for j,k in combinations(range(4),2)],*[wedge(q,k)for q in Z for k in K],*[wedge(K[j],K[k])for j,k in combinations(range(6),2)],*[wedge(q,omega)for q in QQ]);M=s.Matrix.hstack(*[cyclic(B[:,j],s.I)for j in range(B.cols)]);dom=s.QQ_I.poly_ring(lam);N=DomainMatrix.from_Matrix(M).convert_to(dom).nullspace().to_Matrix();N=s.Matrix.vstack(*[(N.row(j)/s.gcd_list(list(N.row(j)))).applyfunc(s.cancel).applyfunc(s.expand)for j in range(N.rows)]);print('FULL_LINEAR_NULLITY',N.rows,flush=True)
 pt={lam:0};M0=M.subs(pt);cols=list(DomainMatrix.from_Matrix(M0).convert_to(s.QQ_I).rref()[1]);rows=list(DomainMatrix.from_Matrix(M0[:,cols].T).convert_to(s.QQ_I).rref()[1]);free=[j for j in range(51)if j not in cols];print('SAMPLE_NULLITY',len(free),flush=True)
 if len(free)==N.rows:
  F=N[:,free];N=(F.inv()*N).applyfunc(s.cancel);den=s.lcm_list([s.denom(v)for v in N]);N=(N*den).applyfunc(s.cancel).applyfunc(s.expand);N=s.Matrix.vstack(*[(N.row(j)/s.gcd_list(list(N.row(j)))).applyfunc(s.cancel).applyfunc(s.expand)for j in range(N.rows)]);print('N_MINOR',s.factor(N[:,free].det()),flush=True);print('M_MINOR',s.factor(unit_det(M[rows,cols],[lam],True)),flush=True)
 z=s.symbols('z:'+str(N.rows));v=N.T*s.Matrix(z);pf=s.expand(v[0]*v[5]-v[1]*v[4]+v[2]*v[3]);print('SS_PF',s.factor(pf),flush=True);print('Q',list(map(s.factor,v[45:51])),flush=True);print('DISC',s.factor(v[46]**2-4*v[45]*v[47]),flush=True)
 Path('work/342_m2_'+name+'.json').write_text(json.dumps({'U0':list(map(str,U0)),'Q':list(map(str,Q)),'N':[[str(v)for v in row]for row in N.tolist()],'kernel_pivot':free,'constraint_rows':rows,'constraint_cols':cols,'SS_Pfaffian':str(pf),'q_coefficients':list(map(str,v[45:51]))},indent=2)+'\n')