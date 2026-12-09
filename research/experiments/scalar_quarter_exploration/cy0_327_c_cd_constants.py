import json,sympy as s,sys
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
from poly_det_units import unit_det
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;q,p0,s0,u0,r,t,k,h,u,v,w,x,y=s.symbols('q p0 s0 u0 r t k h u v w x y');ij=list(combinations(range(11),2))
for name,U,pars,sample in [
 ('N3_c_010',[a*a,a*c,b*c+0*a*d,c*d+1*a*d,d*d+0*a*b],[t],{t:0}),
 ('N3_c_011',[a*a,a*c,b*c+0*a*d,c*d+1*a*d,d*d+1*a*b],[t],{t:0}),
 ('N3_c_000',[a*a,a*c,b*c+0*a*d,c*d+0*a*d,d*d+0*a*b],[t],{t:0}),
 ('N3_c_001',[a*a,a*c,b*c+0*a*d,c*d+0*a*d,d*d+1*a*b],[t],{t:0}),
 ('N3_c_100',[a*a,a*c,b*c+1*a*d,c*d+0*a*d,d*d+0*a*b],[t],{t:0}),
 ('N3_c_101',[a*a,a*c,b*c+1*a*d,c*d+0*a*d,d*d+1*a*b],[t],{t:0}),
 ('N3_cd_0_0_1',[a*a,a*(c+d),b*c,c*d+0*a*b+0*a*d,d*d+1*a*b],[t],{t:0}),
 ('N3_cd_1_0_-1',[a*a,a*(c+d),b*c,c*d+1*a*b+0*a*d,d*d+-1*a*b],[t],{t:0}),
 ('N3_cd_0_0_0',[a*a,a*(c+d),b*c,c*d+0*a*b+0*a*d,d*d+0*a*b],[t],{t:0}),
 ('N3_cd_0_1_0',[a*a,a*(c+d),b*c,c*d+0*a*b+1*a*d,d*d+0*a*b],[t],{t:0})]:
 print('MODEL',name,flush=True);dom=s.QQ_I.poly_ring(*pars)
 Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=DomainMatrix.from_Matrix(M).convert_to(dom).nullspace().to_Matrix();N=s.Matrix.vstack(*[(N.row(j)/s.gcd_list(list(N.row(j)))).applyfunc(s.cancel)for j in range(N.rows)]);n=N.rows;print('KERNEL',n,flush=True)
 rec={'U':list(map(str,U)),'N':[[str(v)for v in row]for row in N.tolist()]};Path('work/327_'+name+'_raw.json').write_text(json.dumps(rec,indent=2)+'\n')
 point=sample;M0=M.subs(point).applyfunc(s.expand);cols=list(DomainMatrix.from_Matrix(M0).convert_to(s.QQ_I).rref()[1]);rows=list(DomainMatrix.from_Matrix(M0[:,cols].T).convert_to(s.QQ_I).rref()[1]);free=[j for j in range(55)if j not in cols];F=N[:,free];print('FREE_MINOR',s.factor(dom.to_sympy(DomainMatrix.from_Matrix(F).convert_to(dom).det())),flush=True)
 N=(F.inv()*N).applyfunc(s.cancel);den=s.lcm_list([s.denom(v)for v in N]);print('NORMALIZED_DENOM',s.factor(den),flush=True)
 if den!=1:N=(den*N).applyfunc(s.expand)
 rec.update(N=[[str(v)for v in row]for row in N.tolist()],kernel_pivot=free,kernel_determinant=str(s.factor(den**n)),constraint_rows=rows,constraint_cols=cols)
 B=M[rows,cols];det=unit_det(B,pars,True)
 print('M_MINOR',s.factor(det),flush=True);rec['constraint_determinant']=str(s.factor(det));co=s.symbols('z:'+str(n));A=s.zeros(11)
 for v,(j,k)in zip(N.T*s.Matrix(co),ij):A[j,k]=v;A[k,j]=-v
 D=s.diag(*([1]*5+[-s.I]*6));C=(D*A*D).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[s.factor(sum(rad[j]*C[j,5+k]for j in range(5)))for k in range(6)];print('H_NONZERO',[j for j,e in enumerate(H)if e!=0],flush=True);rec.update(C=[[str(v)for v in row]for row in C.tolist()],H=list(map(str,H)));Path('work/327_'+name+'_full.json').write_text(json.dumps(rec,indent=2)+'\n')
