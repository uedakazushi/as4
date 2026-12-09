import json,sympy as s,sys
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;t,v,w,x,y=s.symbols('t v w x y');ij=list(combinations(range(11),2))
def U0(tt,vv,ww,xx,yy):return[a*c,a*(d-b),b*d+tt*a*a,c*d+vv*a*a+ww*a*b,b*c+d*d+xx*a*a+yy*a*b]
for name,U,pars,sample in [
 ('trans_bd_K0',U0(-v*v,v,1,x,y),[v,x,y],{v:1,x:3,y:2}),
 ('trans_bd_D0',U0(t,v,1,t+v*y,y),[t,v,y],{t:2,v:3,y:5}),
 ('trans_bd_w0v1',U0(t,1,0,x,0),[t,x],{t:2,x:3}),
 ('trans_bd_wv0y1',U0(t,0,0,x,1),[t,x],{t:2,x:3}),
 ('trans_bd_wvy0',U0(t,0,0,t+1,0),[t],{t:2})]:
 print('MODEL',name,flush=True);dom=s.QQ_I.poly_ring(*pars)
 Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=DomainMatrix.from_Matrix(M).convert_to(dom).nullspace().to_Matrix();N=s.Matrix.vstack(*[(N.row(j)/s.gcd_list(list(N.row(j)))).applyfunc(s.cancel)for j in range(N.rows)]);n=N.rows;print('KERNEL',n,flush=True)
 rec={'U':list(map(str,U)),'N':[[str(v)for v in row]for row in N.tolist()]};Path('work/320_'+name+'_raw.json').write_text(json.dumps(rec,indent=2)+'\n')
 point=sample;M0=M.subs(point).applyfunc(s.expand);cols=list(DomainMatrix.from_Matrix(M0).convert_to(s.QQ_I).rref()[1]);rows=list(DomainMatrix.from_Matrix(M0[:,cols].T).convert_to(s.QQ_I).rref()[1]);free=[j for j in range(55)if j not in cols];F=N[:,free];print('FREE_MINOR',s.factor(dom.to_sympy(DomainMatrix.from_Matrix(F).convert_to(dom).det())),flush=True)
 N=(F.inv()*N).applyfunc(s.cancel);den=s.lcm_list([s.denom(v)for v in N]);print('NORMALIZED_DENOM',s.factor(den),flush=True)
 if den!=1:N=(den*N).applyfunc(s.expand)
 rec.update(N=[[str(v)for v in row]for row in N.tolist()],kernel_pivot=free,kernel_determinant=str(s.factor(den**n)),constraint_rows=rows,constraint_cols=cols)
 B=M[rows,cols];B0=B.subs(point).applyfunc(s.expand);T=(B0.inv()*B).applyfunc(s.expand);ccs=T.strongly_connected_components();print('BLOCKS',list(map(len,ccs)),flush=True);det=dom.to_sympy(DomainMatrix.from_Matrix(B0).convert_to(dom).det())
 for ix in ccs:
  det*=dom.to_sympy(DomainMatrix.from_Matrix(T[ix,ix]).convert_to(dom).det())
 print('M_MINOR',s.factor(det),flush=True);rec['constraint_determinant']=str(s.factor(det));co=s.symbols('z:'+str(n));A=s.zeros(11)
 for v,(j,k)in zip(N.T*s.Matrix(co),ij):A[j,k]=v;A[k,j]=-v
 D=s.diag(*([1]*5+[-s.I]*6));C=(D*A*D).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[s.factor(sum(rad[j]*C[j,5+k]for j in range(5)))for k in range(6)];print('H',H,flush=True);rec.update(C=[[str(v)for v in row]for row in C.tolist()],H=list(map(str,H)));Path('work/320_'+name+'_full.json').write_text(json.dumps(rec,indent=2)+'\n')
