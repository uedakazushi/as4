import json,sys,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
t,u,y,x,v=s.symbols('t u y x v');ij=list(combinations(range(11),2))
models=[('trans_b_reduced_x1',[t,u,y],[{t:0,u:0,y:0},{t:0,u:1,y:0}]),('trans_b_reduced_x0',[u,y],[{u:0,y:0}]),('trans_b_y1v1',[t,u],[{t:0,u:0}]),('trans_b_y1v0',[u],[{u:0}]),('trans_b_zero_x1t1',[v],[{v:0}])]
for name,pars,points in models:
 rec=json.loads(Path('work/319_'+name+'_full.json').read_text());U=list(map(s.sympify,rec['U']));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);dom=s.QQ_I.poly_ring(*pars);N0=s.Matrix(rec['N']);n=N0.rows
 for pi,point in enumerate(points):
  M0=M.subs(point).applyfunc(s.expand);cols=list(DomainMatrix.from_Matrix(M0).convert_to(s.QQ_I).rref()[1]);rows=list(DomainMatrix.from_Matrix(M0[:,cols].T).convert_to(s.QQ_I).rref()[1]);print(name,'POINT',point,'DIM',55-len(cols),flush=True)
  if 55-len(cols)!=n:continue
  free=[j for j in range(55)if j not in cols];N=(N0[:,free].inv()*N0).applyfunc(s.cancel);den=s.factor(s.lcm_list([s.denom(v0)for v0 in N]));N=(den*N).applyfunc(s.expand);print('DEN',den,flush=True);BM=M[rows,cols];B0=BM.subs(point).applyfunc(s.expand);T=(B0.inv()*BM).applyfunc(s.expand);det=dom.to_sympy(DomainMatrix.from_Matrix(B0).convert_to(dom).det())
  for ix in T.strongly_connected_components():det*=dom.to_sympy(DomainMatrix.from_Matrix(T[ix,ix]).convert_to(dom).det())
  det=s.factor(det);print('M_MINOR',det,flush=True);co=s.symbols('z:'+str(n));B=s.zeros(11)
  for value,(j,k)in zip(N.T*s.Matrix(co),ij):B[j,k]=value;B[k,j]=-value
  D=s.diag(*([1]*5+[-s.I]*6));C=(D*B*D).applyfunc(s.expand)
  def pf4(ix):
   j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
  rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[s.factor(sum(rad[j]*C[j,5+k]for j in range(5)))for k in range(6)];print('H',H,flush=True);out=dict(rec);out.update(N=[[str(v0)for v0 in row]for row in N.tolist()],kernel_pivot=free,kernel_determinant=str(den**n),constraint_rows=rows,constraint_cols=cols,constraint_determinant=str(det),C=[[str(v0)for v0 in row]for row in C.tolist()],H=list(map(str,H)),sample_point={str(k):str(v0)for k,v0 in point.items()});Path('work/319_'+name+'_minimal'+str(pi)+'.json').write_text(json.dumps(out,indent=2)+'\n')
