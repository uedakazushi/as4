import json,sympy as s,sys
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
from poly_det_units import unit_det
from rect_minor import rect_minor,ordered_det
from real_unit_kernel import real_unit_kernel
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic,INDEX,WORDS
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;q,p0,s0,u0,r,t,k,h,u,v,w,x,y=s.symbols('q p0 s0 u0 r t k h u v w x y');ij=list(combinations(range(11),2))
models=[]
k,p0,q0,r0=s.symbols('k p0 q0 r0')
def V(k,t,u,v,x,y):return[a*b,a*(c+k*d),c*c+t*a*a+u*a*d,d*d+v*a*a,b*(c+d)+x*a*a+y*a*d]
def add(name,p):models.append(('D1_dir_'+name,V(*p),[k,p0,q0,r0],{k:2,p0:3,q0:5,r0:7}))
add('Bkm1',(-1,p0,1,q0,1,0))
add('N0',(-1,p0,0,p0+1,0,0))
add('N1',(-1,p0,0,p0+1,0,1))
add('P',(-1,1,0,1,p0,1))
add('Q',(-1,1,0,1,1,0))
add('Jkm1',(-1,0,0,0,1,1))
add('Kkm1',(-1,0,0,0,1,0))
add('Bk1',(1,p0,1,q0,1,0))
add('Gk0',(0,0,0,1,p0,1))
add('AF1',(k,p0,1,q0,p0-k*k*q0,1))
add('AF2',(k,(1-k*k)*r0*r0+q0+r0,1,q0,r0,1))
add('DF',(k,1,0,1+(k*k-1)*q0*q0,q0,1))
# T=0 boundary is a polynomial basis after scaling the d²+v a² generator.
models.append(('D1_dir_DT',[a*b,a*(c+k*d),c*c+a*a,k*k*d*d+a*a,b*(c+d)+q0*a*a+a*d],[k,q0],{k:2,q0:3}))
for e in [1,-1]:
 models.append(('D1_dir_ET'+str(e),[a*b,a*(c+k*d),c*c+a*a,k*k*d*d+e*a*a,b*(c+d)+a*a],[k],{k:2}))
for name,U,pars,sample in models:
 if Path('work/371_'+name+'_full.json').exists():continue
 print('MODEL',name,flush=True);dom=s.QQ_I.poly_ring(*pars)
 Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);phase0=[s.Integer(1)]*5+[s.I]*6;colsphase=s.diag(*[phase0[j]*phase0[l]for j,l in ij]);Mp=M*colsphase;Rc=((Mp+Mp.applyfunc(lambda e:s.expand(e).xreplace({s.I:-s.I})))/2).applyfunc(s.expand);N=real_unit_kernel(Rc,pars)*colsphase;N=s.Matrix.vstack(*[(N.row(j)/s.gcd_list(list(N.row(j)))).applyfunc(s.cancel)for j in range(N.rows)]);n=N.rows;print('KERNEL',n,flush=True)
 rec={'U':list(map(str,U)),'N':[[str(v)for v in row]for row in N.tolist()]};Path('work/371_'+name+'_raw.json').write_text(json.dumps(rec,indent=2)+'\n')
 point=sample;M0=M.subs(point).applyfunc(s.expand);cols=list(DomainMatrix.from_Matrix(M0).convert_to(s.QQ_I).rref()[1]);rows=list(DomainMatrix.from_Matrix(M0[:,cols].T).convert_to(s.QQ_I).rref()[1]);free=[j for j in range(55)if j not in cols]
 if len(free)!=n:print('SAMPLE_RANK_JUMP',len(free),n,flush=True);continue
 F=N[:,free];print('FREE_MINOR',s.factor(dom.to_sympy(DomainMatrix.from_Matrix(F).convert_to(dom).det())),flush=True)
 N=(F.inv()*N).applyfunc(s.cancel);den=s.lcm_list([s.denom(v)for v in N]);print('NORMALIZED_DENOM',s.factor(den),flush=True)
 if den!=1:N=(den*N).applyfunc(s.cancel).applyfunc(s.expand)
 N=s.Matrix.vstack(*[(N.row(j)/s.gcd_list(list(N.row(j)))).applyfunc(s.cancel).applyfunc(s.expand)for j in range(N.rows)]);kd=s.factor(dom.to_sympy(DomainMatrix.from_Matrix(N[:,free]).convert_to(dom).det()));print('PRIMITIVE_KMINOR',kd,flush=True)
 rec.update(N=[[str(v)for v in row]for row in N.tolist()],kernel_pivot=free,kernel_determinant=str(kd),constraint_rows=rows,constraint_cols=cols)
 phase=[s.Integer(1)]*5+[s.I]*6;Mp=M*s.diag(*[phase[j]*phase[l]for j,l in ij]);bar=Mp.applyfunc(lambda e:s.expand(e).xreplace({s.I:-s.I}));R=((Mp+bar)/2).applyfunc(s.expand);perm=[INDEX[(word[::-1])[1:]+(word[::-1])[:1]]for word in WORDS];assert(Mp-R+s.I*R[perm,:]).applyfunc(s.expand)==s.zeros(256,55);rows,cols=rect_minor(R,pars,point,55-n);rec.update(real_constraint_rows=rows,real_constraint_cols=cols,real_constraint_permutation=perm);B=R[rows,cols];det=ordered_det(B,pars)
 print('M_MINOR',det,flush=True);rec['real_constraint_determinant']=str(det);co=s.symbols('z:'+str(n));A=s.zeros(11)
 for v,(j,k)in zip(N.T*s.Matrix(co),ij):A[j,k]=v;A[k,j]=-v
 D=s.diag(*([1]*5+[-s.I]*6));C=(D*A*D).applyfunc(s.expand)
 ddom=s.QQ_I.poly_ring(*(pars+list(co)));CC=[[ddom.from_sympy(v)for v in row]for row in C.tolist()]
 def pf4(ix):
  j,k,l,m=ix;return CC[j][k]*CC[l][m]-CC[j][l]*CC[k][m]+CC[j][m]*CC[k][l]
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[ddom.to_sympy(sum((rad[j]*CC[j][5+k]for j in range(5)),ddom.zero))for k in range(6)];print('H_NONZERO',[j for j,e in enumerate(H)if e!=0],flush=True);rec.update(C=[[str(v)for v in row]for row in C.tolist()],H=list(map(str,H)));Path('work/371_'+name+'_full.json').write_text(json.dumps(rec,indent=2)+'\n')
