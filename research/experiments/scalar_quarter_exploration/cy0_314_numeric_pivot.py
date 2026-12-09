import json,sympy as s,sys
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;x,y,r=s.symbols('x y r');ij=list(combinations(range(11),2))
t,v,x,w,y=s.symbols('t v x w y')
for name,U,pars,point in [('ann3',[a*(b-c),a*(b-d),b*c+t*a*a,b*d+v*a*a+w*a*b,c*d+x*a*a+y*a*b],[t,v,x,w,y],{t:0,v:1,x:0,w:0,y:1})]:
 Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);dom=s.QQ_I.poly_ring(*pars)if pars else s.QQ_I;N=DomainMatrix.from_Matrix(M).convert_to(dom).nullspace().to_Matrix();N=s.Matrix.vstack(*[(N.row(j)/s.gcd_list(list(N.row(j)))).applyfunc(s.cancel)for j in range(N.rows)]);n=N.rows;print(name,'KERNEL',n,flush=True);Path('work/314_ann3_raw_kernel.json').write_text(json.dumps({'U':list(map(str,U)),'N':[[str(v)for v in row]for row in N.tolist()]},indent=2)+'\n');print('SAVED_RAW_KERNEL',flush=True);Ns=N.subs(dict(zip(pars,[1,2,3,5,7])));piv=list(DomainMatrix.from_Matrix(Ns).convert_to(s.QQ_I).rref()[1]);assert len(piv)==4;print('NUMERIC_PIVOTS',piv,flush=True);Path('work/314_ann3_raw_kernel.json').write_text(json.dumps({'U':list(map(str,U)),'N':[[str(v)for v in row]for row in N.tolist()],'kernel_pivot':piv},indent=2)+'\n');ndet=s.factor(dom.to_sympy(DomainMatrix.from_Matrix(N[:,piv]).convert_to(dom).det()));print('N_MINOR',ndet,flush=True)
 Path('work/314_ann3_early.json').write_text(json.dumps({'U':list(map(str,U)),'N':[[str(v)for v in row]for row in N.tolist()],'kernel_pivot':piv,'kernel_determinant':str(ndet)},indent=2)+'\n')
 M0=M.subs(point);cols=list(DomainMatrix.from_Matrix(M0).convert_to(s.QQ_I).rref()[1]);rows=list(DomainMatrix.from_Matrix(M0[:,cols].T).convert_to(s.QQ_I).rref()[1]);det=DomainMatrix.from_Matrix(M[rows,cols]).convert_to(dom).det();det=dom.to_sympy(det);print('M_MINOR',s.factor(det),flush=True)
 co=s.symbols('z:'+str(n));B=s.zeros(11)
 for coef,(j,k)in zip(N.T*s.Matrix(co),ij):B[j,k]=coef;B[k,j]=-coef
 D=s.diag(*([1]*5+[-s.I]*6));C=(D*B*D).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[s.factor(sum(rad[j]*C[j,5+k]for j in range(5)))for k in range(6)];print('H',H,flush=True)
 Path('work/314_'+name+'.json').write_text(json.dumps({'U':list(map(str,U)),'N':[[str(v)for v in N.row(j)]for j in range(n)],'kernel_pivot':piv,'kernel_determinant':str(ndet),'constraint_rows':rows,'constraint_cols':cols,'constraint_determinant':str(s.factor(det)),'C':[[str(v)for v in C.row(j)]for j in range(11)],'H':list(map(str,H))},indent=2)+'\n')
