import json,sys,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
from poly_det_units import unit_det
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
r,t,k,h,x,y=s.symbols('r t k h x y');ij=list(combinations(range(11),2))
for prefix,name,pars,point in [
 ('322','rnonzero_D0_shifted',[r,k,h,y],{r:1,k:1,h:0,y:1}),
 ('321','rnonzero_w0A1',[r,t,x],{r:1,t:0,x:1}),
 ('322','D0_r1',[k,h,y],{k:1,h:0,y:1}),
 ('322','w0A1_r1',[t,x],{t:0,x:1})]:
 print('MODEL',name,flush=True);rec=json.loads(Path('work/'+prefix+'_'+name+'_full.json').read_text());U=list(map(s.sympify,rec['U']));N=s.Matrix(rec['N']);Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);M0=M.subs(point).applyfunc(s.expand);cols=list(DomainMatrix.from_Matrix(M0).convert_to(s.QQ_I).rref()[1]);rows=list(DomainMatrix.from_Matrix(M0[:,cols].T).convert_to(s.QQ_I).rref()[1]);free=[j for j in range(55)if j not in cols];F=N[:,free];print('N_FREE_DET',s.factor(F.det()),flush=True)
 N=(F.inv()*N).applyfunc(s.cancel);den=s.lcm_list([s.denom(v)for v in N]);print('DEN',s.factor(den),flush=True);N=(den*N).applyfunc(s.expand);rec.update(N=[[str(v)for v in row]for row in N.tolist()],kernel_pivot=free,kernel_determinant=str(s.factor(den**N.rows)),constraint_rows=rows,constraint_cols=cols)
 det=unit_det(M[rows,cols],pars,True);print('M_MINOR',det,flush=True);rec['constraint_determinant']=str(det);co=s.symbols('z:'+str(N.rows));B=s.zeros(11)
 for value,(j,l)in zip(N.T*s.Matrix(co),ij):B[j,l]=value;B[l,j]=-value
 D=s.diag(*([1]*5+[-s.I]*6));C=(D*B*D).applyfunc(s.expand)
 def pf4(ix):
  j,l,m,n=ix;return s.expand(C[j,l]*C[m,n]-C[j,m]*C[l,n]+C[j,n]*C[l,m])
 rad=[(-1)**j*pf4(tuple(l for l in range(5)if l!=j))for j in range(5)];H=[s.factor(sum(rad[j]*C[j,5+l]for j in range(5)))for l in range(6)];print('H',H,flush=True);rec.update(C=[[str(v)for v in row]for row in C.tolist()],H=list(map(str,H)));Path('work/322_'+name+'_rebased.json').write_text(json.dumps(rec,indent=2)+'\n')
