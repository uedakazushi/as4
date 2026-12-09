import json,sympy as s,sys
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;x,y,r=s.symbols('x y r');ij=list(combinations(range(11),2))
l=s.symbols('l')
for name,U,pars,point in [
('y1_t0w0',[a*c,a*d,b*c,b*d+a*a,c*d+a*b],[],{}),
('y1_t0w1',[a*c,a*d,b*c,b*d+a*a+a*b,c*d+a*b],[],{}),
('x1_e0',[a*c,a*d,b*c+a*b,b*d+l*a*b,c*d+a*a],[l],{l:2}),
('x1_e1',[a*c,a*d,b*c+a*b,b*d+a*a+l*a*b,c*d+a*a],[l],{l:2}),
('x1_zero',[a*c,a*d,b*c,b*d,c*d+a*a],[],{}),
('x1_one',[a*c,a*d,b*c+a*a,b*d,c*d+a*a],[],{}),
('x1_two',[a*c,a*d,b*c+a*a,b*d+a*a,c*d+a*a],[],{}),
('x0_delta_w0',[a*c,a*d,b*c+a*b,b*d+a*a,c*d],[],{}),
('x0_delta_w1',[a*c,a*d,b*c+a*b,b*d+a*a+a*b,c*d],[],{}),
('x0_zero_one',[a*c,a*d,b*c+a*a,b*d,c*d],[],{}),
('x0_zero_two',[a*c,a*d,b*c+a*a,b*d+a*a,c*d],[],{})]:
 Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);dom=s.QQ_I.poly_ring(*pars)if pars else s.QQ_I;N=DomainMatrix.from_Matrix(M).convert_to(dom).nullspace().to_Matrix();N=s.Matrix.vstack(*[(N.row(j)/s.gcd_list(list(N.row(j)))).applyfunc(s.cancel)for j in range(N.rows)]);n=N.rows;print(name,'KERNEL',n,flush=True);fd=s.QQ_I.frac_field(*pars)if pars else s.QQ_I;piv=list(DomainMatrix.from_Matrix(N).convert_to(fd).rref()[1]);ndet=s.factor(N[:,piv].det());print('N_MINOR',ndet,flush=True)
 M0=M.subs(point);cols=list(DomainMatrix.from_Matrix(M0).convert_to(s.QQ_I).rref()[1]);rows=list(DomainMatrix.from_Matrix(M0[:,cols].T).convert_to(s.QQ_I).rref()[1]);det=DomainMatrix.from_Matrix(M[rows,cols]).convert_to(dom).det();det=dom.to_sympy(det);print('M_MINOR',s.factor(det),flush=True)
 co=s.symbols('z:'+str(n));B=s.zeros(11)
 for coef,(j,k)in zip(N.T*s.Matrix(co),ij):B[j,k]=coef;B[k,j]=-coef
 D=s.diag(*([1]*5+[-s.I]*6));C=(D*B*D).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[s.factor(sum(rad[j]*C[j,5+k]for j in range(5)))for k in range(6)];print('H',H,flush=True)
 Path('work/311_'+name+'.json').write_text(json.dumps({'U':list(map(str,U)),'N':[[str(v)for v in N.row(j)]for j in range(n)],'kernel_pivot':piv,'kernel_determinant':str(ndet),'constraint_rows':rows,'constraint_cols':cols,'constraint_determinant':str(s.factor(det)),'C':[[str(v)for v in C.row(j)]for j in range(11)],'H':list(map(str,H))},indent=2)+'\n')
