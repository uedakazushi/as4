import json,sympy as s,sys
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
from poly_det_units import unit_det
from rect_minor import rect_minor,ordered_det
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;q,p0,s0,u0,r,t,k,h,u,v,w,x,y=s.symbols('q p0 s0 u0 r t k h u v w x y');ij=list(combinations(range(11),2))
models=[]
def BD(t,v,w,x,y):return[a*b,a*d,c*c+t*a*a,d*d+v*a*a+w*a*c,b*c+x*a*a+y*a*c]
def add(name,p):models.append(('D0_bd_'+name,BD(*p),[t,x],{t:2,x:3}))
add('A',(1,t,1,x,1))
add('B',(1,t,1,1,0))
add('C',(1,t,1,0,0))
add('D',(1,1,0,x,1))
add('E',(1,1,0,1,0))
add('F',(1,1,0,0,0))
add('G',(1,0,0,x,1))
add('H',(1,0,0,1,0))
add('J',(0,1,1,x,1))
add('K',(0,1,1,1,0))
add('L',(0,1,1,0,0))
for e in range(2):add('M'+str(e),(0,0,1,1,e))
for e in range(2):
 for f in range(2):add('N'+str(e)+str(f),(0,1,0,e,f))
for e in range(2):add('P'+str(e),(0,0,0,1,e))
for name,U,pars,sample in models:
 if Path('work/357v2_'+name+'_full.json').exists():continue
 print('MODEL',name,flush=True);dom=s.QQ_I.poly_ring(*pars)
 Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=DomainMatrix.from_Matrix(M).convert_to(dom).nullspace().to_Matrix();N=s.Matrix.vstack(*[(N.row(j)/s.gcd_list(list(N.row(j)))).applyfunc(s.cancel)for j in range(N.rows)]);n=N.rows;print('KERNEL',n,flush=True)
 rec={'U':list(map(str,U)),'N':[[str(v)for v in row]for row in N.tolist()]};Path('work/357v2_'+name+'_raw.json').write_text(json.dumps(rec,indent=2)+'\n')
 point=sample;M0=M.subs(point).applyfunc(s.expand);cols=list(DomainMatrix.from_Matrix(M0).convert_to(s.QQ_I).rref()[1]);rows=list(DomainMatrix.from_Matrix(M0[:,cols].T).convert_to(s.QQ_I).rref()[1]);free=[j for j in range(55)if j not in cols]
 if len(free)!=n:print('SAMPLE_RANK_JUMP',len(free),n,flush=True);continue
 F=N[:,free];print('FREE_MINOR',s.factor(dom.to_sympy(DomainMatrix.from_Matrix(F).convert_to(dom).det())),flush=True)
 N=(F.inv()*N).applyfunc(s.cancel);den=s.lcm_list([s.denom(v)for v in N]);print('NORMALIZED_DENOM',s.factor(den),flush=True)
 if den!=1:N=(den*N).applyfunc(s.cancel).applyfunc(s.expand)
 N=s.Matrix.vstack(*[(N.row(j)/s.gcd_list(list(N.row(j)))).applyfunc(s.cancel).applyfunc(s.expand)for j in range(N.rows)]);kd=s.factor(dom.to_sympy(DomainMatrix.from_Matrix(N[:,free]).convert_to(dom).det()));print('PRIMITIVE_KMINOR',kd,flush=True)
 rec.update(N=[[str(v)for v in row]for row in N.tolist()],kernel_pivot=free,kernel_determinant=str(kd),constraint_rows=rows,constraint_cols=cols)
 rows,cols=rect_minor(M,pars,point,55-n);rec.update(constraint_rows=rows,constraint_cols=cols,ordered_minor=True);B=M[rows,cols];det=ordered_det(B,pars)
 print('M_MINOR',det,flush=True);rec['constraint_determinant']=str(det);co=s.symbols('z:'+str(n));A=s.zeros(11)
 for v,(j,k)in zip(N.T*s.Matrix(co),ij):A[j,k]=v;A[k,j]=-v
 D=s.diag(*([1]*5+[-s.I]*6));C=(D*A*D).applyfunc(s.expand)
 ddom=s.QQ_I.poly_ring(*(pars+list(co)));CC=[[ddom.from_sympy(v)for v in row]for row in C.tolist()]
 def pf4(ix):
  j,k,l,m=ix;return CC[j][k]*CC[l][m]-CC[j][l]*CC[k][m]+CC[j][m]*CC[k][l]
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[ddom.to_sympy(sum((rad[j]*CC[j][5+k]for j in range(5)),ddom.zero))for k in range(6)];print('H_NONZERO',[j for j,e in enumerate(H)if e!=0],flush=True);rec.update(C=[[str(v)for v in row]for row in C.tolist()],H=list(map(str,H)));Path('work/357v2_'+name+'_full.json').write_text(json.dumps(rec,indent=2)+'\n')
