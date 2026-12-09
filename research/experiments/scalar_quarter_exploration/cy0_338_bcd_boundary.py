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
 ('N3_sf_bcd_u1w1_A0',[a*b,a*(c-d),b*c+t*a*a+a*d,c*d+(t+x)*a*a+a*d,d*d+x*a*a],[t,x],{t:0,x:1}),
 ('N3_sf_bcd_u1w1_K0',[a*b,a*(c-d),b*c+t*a*a+a*d,c*d+(t-1)*v*a*a+a*d,d*d+t*v*a*a],[t,v],{t:0,v:1}),
 ('N3_sf_bcd_u0w1_t1_vx',[a*b,a*(c-d),b*c+a*a,c*d+x*a*a+a*d,d*d+x*a*a],[x],{x:0}),
 ('N3_sf_bcd_u1w0_t1_vx',[a*b,a*(c-d),b*c+a*a+a*d,c*d+x*a*a,d*d+x*a*a],[x],{x:0}),
 ('N3_sf_bcd_u1w0_t0v1_x1',[a*b,a*(c-d),b*c+a*d,c*d+a*a,d*d+a*a],[t],{t:0}),
 ('N3_sf_bcd_u0w0_t1v1_x1',[a*b,a*(c-d),b*c+a*a,c*d+a*a,d*d+a*a],[t],{t:0}),
 ('N3_sf_bcd_u0w1_t0_v0',[a*b,a*(c-d),b*c,c*d+a*d,d*d+x*a*a],[x],{x:1}),
 ('N3_sf_bcd_u0w1_t0_x0',[a*b,a*(c-d),b*c,c*d+v*a*a+a*d,d*d],[v],{v:1}),
 ('N3_sf_bcd_u0w1_t0_vx',[a*b,a*(c-d),b*c,c*d+x*a*a+a*d,d*d+x*a*a],[x],{x:1}),
 ('N3_sf_bcd_u0w0_t0_patch',[a*b,a*(c-d),b*c,c*d+(x+1)*a*a,d*d+x*a*a],[x],{x:-1})]:
 print('MODEL',name,flush=True);dom=s.QQ_I.poly_ring(*pars)
 Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=DomainMatrix.from_Matrix(M).convert_to(dom).nullspace().to_Matrix();N=s.Matrix.vstack(*[(N.row(j)/s.gcd_list(list(N.row(j)))).applyfunc(s.cancel)for j in range(N.rows)]);n=N.rows;print('KERNEL',n,flush=True)
 rec={'U':list(map(str,U)),'N':[[str(v)for v in row]for row in N.tolist()]};Path('work/338_'+name+'_raw.json').write_text(json.dumps(rec,indent=2)+'\n')
 point=sample;M0=M.subs(point).applyfunc(s.expand);cols=list(DomainMatrix.from_Matrix(M0).convert_to(s.QQ_I).rref()[1]);rows=list(DomainMatrix.from_Matrix(M0[:,cols].T).convert_to(s.QQ_I).rref()[1]);free=[j for j in range(55)if j not in cols]
 if len(free)!=n:print('SAMPLE_RANK_JUMP',len(free),n,flush=True);continue
 F=N[:,free];print('FREE_MINOR',s.factor(dom.to_sympy(DomainMatrix.from_Matrix(F).convert_to(dom).det())),flush=True)
 N=(F.inv()*N).applyfunc(s.cancel);den=s.lcm_list([s.denom(v)for v in N]);print('NORMALIZED_DENOM',s.factor(den),flush=True)
 if den!=1:N=(den*N).applyfunc(s.cancel).applyfunc(s.expand)
 N=s.Matrix.vstack(*[(N.row(j)/s.gcd_list(list(N.row(j)))).applyfunc(s.cancel).applyfunc(s.expand)for j in range(N.rows)]);kd=s.factor(dom.to_sympy(DomainMatrix.from_Matrix(N[:,free]).convert_to(dom).det()));print('PRIMITIVE_KMINOR',kd,flush=True)
 rec.update(N=[[str(v)for v in row]for row in N.tolist()],kernel_pivot=free,kernel_determinant=str(kd),constraint_rows=rows,constraint_cols=cols)
 B=M[rows,cols];det=unit_det(B,pars,True)
 print('M_MINOR',s.factor(det),flush=True);rec['constraint_determinant']=str(s.factor(det));co=s.symbols('z:'+str(n));A=s.zeros(11)
 for v,(j,k)in zip(N.T*s.Matrix(co),ij):A[j,k]=v;A[k,j]=-v
 D=s.diag(*([1]*5+[-s.I]*6));C=(D*A*D).applyfunc(s.expand)
 ddom=s.QQ_I.poly_ring(*(pars+list(co)));CC=[[ddom.from_sympy(v)for v in row]for row in C.tolist()]
 def pf4(ix):
  j,k,l,m=ix;return CC[j][k]*CC[l][m]-CC[j][l]*CC[k][m]+CC[j][m]*CC[k][l]
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[ddom.to_sympy(sum((rad[j]*CC[j][5+k]for j in range(5)),ddom.zero))for k in range(6)];print('H_NONZERO',[j for j,e in enumerate(H)if e!=0],flush=True);rec.update(C=[[str(v)for v in row]for row in C.tolist()],H=list(map(str,H)));Path('work/338_'+name+'_full.json').write_text(json.dumps(rec,indent=2)+'\n')
