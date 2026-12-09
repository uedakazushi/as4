"""Exact all-parameter exclusion for scalar quarter one point double axis net transverse bd excluded."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_double_axis_net_transverse_bd_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
def V(qq,tt,uu,vv,ww,xx,yy):return[a*(c-qq*b),a*d,b*c+tt*a*a+uu*a*b,d*(b-c)+vv*a*a+ww*a*b,d*d+xx*a*a+yy*a*b]
def G(qq,tt,vv,ww,xx,yy):return V(qq,tt,0,vv,ww,xx,yy)
def G0(tt,uu,vv,ww,xx,yy):return V(0,tt,uu,vv,ww,xx,yy)
def detpoly(B,pars):
 dom=s.QQ_I.poly_ring(*pars);M=DomainMatrix.from_Matrix(B.applyfunc(s.expand)).convert_to(dom).to_list();n=len(M);factor=dom.one
 while n:
  rn=[sum(bool(v)for v in row)for row in M];cn=[sum(bool(M[i][j])for i in range(n))for j in range(n)]
  choices=[((rn[i]-1)*(cn[j]-1),i,j)for i in range(n)for j in range(n)if M[i][j] and M[i][j].is_ground]
  if not choices:break
  _,i,j=min(choices)
  if i:M[0],M[i]=M[i],M[0];factor=-factor
  if j:
   for row in M:row[0],row[j]=row[j],row[0]
   factor=-factor
  p=M[0][0];factor*=p;inv=dom.exquo(dom.one,p);top=M[0];M=[[M[i][j]-M[i][0]*inv*top[j]if M[i][0]and top[j]else M[i][j]for j in range(1,n)]for i in range(1,n)];n-=1
 value=dom.one if not n else DomainMatrix(M,(n,n),dom).det();return dom.to_sympy(factor*value)
def minor(M,rec,pars,expected,n):
 rows,cols=rec['constraint_rows'],rec['constraint_cols'];assert len(rows)==len(cols)==55-n;value=ordered_det(M[rows,cols],pars);assert s.expand(value-expected)==0;return s.expand(value)





def ordered_det(B,pars):
 dom=s.QQ_I.poly_ring(*pars);mat=DomainMatrix.from_Matrix(B).convert_to(dom).to_list();fac=dom.one;n=len(mat)
 while n and mat[0][0]and mat[0][0].is_ground:
  p=mat[0][0];fac*=p;inv=dom.exquo(dom.one,p);top=mat[0];mat=[[mat[i][j]-mat[i][0]*inv*top[j]if mat[i][0]and top[j]else mat[i][j]for j in range(1,n)]for i in range(1,n)];n-=1
 if n<=4:
  from itertools import permutations
  val=dom.zero
  for perm in permutations(range(n)):
   term=dom.one
   for i,j in enumerate(perm):term*=mat[i][j]
   val+=(-1)**sum(perm[i]>perm[j]for i in range(n)for j in range(i+1,n))*term
 else:val=DomainMatrix(mat,(n,n),dom).det()
 return dom.to_sympy(fac*val)
modeldata=[]
def BD(t,v,w,x,y):return[a*b,a*d,c*c+t*a*a,d*d+v*a*a+w*a*c,b*c+x*a*a+y*a*c]
def add(name,p):modeldata.append(('D0_bd_'+name,BD(*p),[t,x],{t:2,x:3}))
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
add('Avx',(1,x,1,x,1))
add('AxI',(1,t,1,s.I,1))
add('AxmI',(1,t,1,-s.I,1))
add('DxI',(1,1,0,s.I,1))
add('DxmI',(1,1,0,-s.I,1))
add('J0',(0,1,1,0,1))
add('J1',(0,1,1,1,1))

metadata={'D0_bd_A': (1, '1', '(512 + 512*I)*(-t + x)**2*(x**2 + 1)'), 'D0_bd_Avx': (3, '2', '(-256 + 256*I)*(x**2 + 1)'), 'D0_bd_AxI': (2, '1', 't**2*(512 - 512*I) + t*(-1024 - 1024*I) - 512 + 512*I'), 'D0_bd_AxmI': (2, '1', 't**2*(-512 + 512*I) + t*(-1024 - 1024*I) + 512 - 512*I'), 'D0_bd_B': (1, '1', '-256 + 256*I'), 'D0_bd_C': (5, '1', '16 + 16*I'), 'D0_bd_D': (1, '1', '(512 - 512*I)*(x**2 + 1)'), 'D0_bd_DxI': (2, '1', '512 - 512*I'), 'D0_bd_DxmI': (2, '1', '512 - 512*I'), 'D0_bd_E': (3, '2', '512'), 'D0_bd_F': (5, '1', '-32*I'), 'D0_bd_G': (3, '1', '(256 + 256*I)*(x**2 + 1)'), 'D0_bd_H': (3, '1', '256'), 'D0_bd_J0': (2, '1', '-512 - 512*I'), 'D0_bd_J1': (3, '2', '64 - 64*I'), 'D0_bd_J': (1, '1', 'x**2*(512 + 512*I)*(x - 1)**2'), 'D0_bd_K': (1, '1', '-512 + 512*I'), 'D0_bd_L': (5, '1', '-64*I'), 'D0_bd_M0': (1, '1', '1024 + 1024*I'), 'D0_bd_M1': (1, '1', '-1024 - 1024*I'), 'D0_bd_N00': (5, '1', '-64'), 'D0_bd_N01': (2, '1', '256 - 256*I'), 'D0_bd_N10': (3, '2', '-256*I'), 'D0_bd_N11': (1, '1', '-1024 - 1024*I'), 'D0_bd_P0': (3, '1', '-128'), 'D0_bd_P1': (3, '1', '128 + 128*I')}
models={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U,pars,sample in modeldata}
assert len(proof['families'])==26
hzero=[];checked=[]
for rec in proof['families']:
 name=rec['name'];tail=name;U,n,kdet,mdet=models[tail];pars=[t,x];checked.append(tail);assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True)
assert len(hzero)==26 and set(checked)==set(models)
a,b,c,d=Y;t,u,v,w,x,y,A,B,C,D=s.symbols('t u v w x y A B C D')
def BD(t,v,w,x,y):return[a*b,a*d,c*c+t*a*a,d*d+v*a*a+w*a*c,b*c+x*a*a+y*a*c]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
assert space([a*b,a*d,c*c+t*a*a+u*a*c,d*d+v*a*a+w*a*c,b*c+x*a*a+y*a*c],BD(t-u*u/4,v-w*u/2,w,x-y*u/2,y),{c:c-u*a/2})==1
space(BD(t,v,w,x,y),BD(A*A*t/C**2,A*A*v/D**2,A*C*w/D**2,A*A*x/(B*C),A*y/B),{a:A*a,b:B*b,c:C*c,d:D*d})
weights=[[2,0,-2,0],[2,0,0,-2],[1,0,1,-2],[2,-1,-1,0],[1,-1,0,0]]
for ix in [(0,2,4),(0,2,3),(0,1,4),(0,1,3),(0,4),(0,3),(1,2,4),(1,2,3),(2,3,4),(1,3,4),(3,4)]:assert s.Matrix([weights[j]for j in ix]).rank()==len(ix)
assert [s.expand(f.subs({a:1,b:0,d:0}))for f in BD(t,v,w,x,y)[2:]]==[c*c+t,v+w*c,x+y*c]
print('BD_TORUS_NORMALIZATION_PASS;NO_FLAG_CHANGING_SHEAR_USED')

report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point support,D0=<c²,d²,bc>,U cap aV=<ab,ad>.','normal_model_count':19,'full_kernel_count':26,'all_H_zero_count':26,'conclusion':'Every graph coefficient and every admissible boundary is excluded.','normalization_caution':'The rejected b->b+Xc does not preserve this flag and is not used.','limitations':['Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: the transverse bd flag of the one-point double-axis net is excluded')
