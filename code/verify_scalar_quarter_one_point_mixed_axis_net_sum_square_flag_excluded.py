"""Exact all-parameter exclusion for scalar quarter one point double axis net transverse bd excluded."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_mixed_axis_net_sum_square_flag_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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
plane_z=s.Symbol('z')
def KK(u,w,y,z):return[a*a,a*(c+d),c*c+u*a*b,d*d+w*a*b,b*(c+d)+y*a*b+z*a*d]
modeldata=[('D1_sq_Kuz',KK(1,t,0,1)),('D1_sq_Kwy',KK(0,1,1,plane_z)),('D1_sq_Kwz',KK(0,1,0,1)),('D1_sq_Kw',KK(0,1,0,0)),('D1_sq_Kyz',KK(0,0,1,1)),('D1_sq_Ky',KK(0,0,1,0)),('D1_sq_K0',KK(0,0,0,0))]
metadata={'D1_sq_Kuz': (5, '1', '(128 + 128*I)*(t - 1)**2'), 'D1_sq_Kwy': (5, '-8', '-256 + 256*I'), 'D1_sq_Kwz': (5, '8', '-128 - 128*I'), 'D1_sq_Kw': (5, '4', '-128 + 128*I'), 'D1_sq_Kyz': (5, '1', '2048'), 'D1_sq_Ky': (5, '1', '1024*I'), 'D1_sq_K0': (7, '1', '-128 + 128*I')}
models={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U in modeldata}
assert len(proof['families'])==7
hzero=[];checked=[]
for rec in proof['families']:
 name=rec['name'];tail=name;U,n,kdet,mdet=models[tail];pars=[t,plane_z];checked.append(tail);assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True)
assert len(hzero)==7 and set(checked)==set(models)
a,b,c,d=Y;t,u,v,w,x,y,z,A,B,C=s.symbols('t u v w x y z A B C')
def graph(u,w,y,z):return[a*a,a*(c+d),c*c+u*a*b,d*d+w*a*b,b*(c+d)+y*a*b+z*a*d]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.cancel)==s.zeros(16,Q.cols);assert s.cancel(T.det())!=0;return s.factor(T.det())
full=[a*a,a*(c+d),c*c+u*a*b+v*a*d,d*d+w*a*b+x*a*d,b*(c+d)+y*a*b+z*a*d]
assert space(full,graph(u,w,y+(v-x)/2,z),{c:c+v*a/2,d:d-x*a/2})==1
space(graph(u,w,y,z),graph(A*B*u/C**2,A*B*w/C**2,A*y/C,A*z/B),{a:A*a,b:B*b,c:C*c,d:C*d})
for ii in [(0,1),(0,2),(1,2)]:assert s.Matrix([[1,1,-2],[1,0,-1],[1,-1,0]])[list(ii),:].rank()==2
P=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs(d,-c)))for f in graph(1,t,0,0)]);Q=s.Matrix.hstack(*map(tensor_quad,[a*a,c*c,a*b]));T=s.Matrix([[1,0,0,0,0],[0,0,1,1,0],[0,0,1,t,0]]);assert Q*T==P and s.expand(T[:,[0,2,3]].det()-(t-1))==0
P0=P.subs(t,1);Q0=s.Matrix.hstack(*map(tensor_quad,[a*a,c*c+a*b]));T0=s.Matrix([[1,0,0,0,0],[0,0,1,1,0]]);assert Q0*T0==P0 and T0[:,[0,2]].det()==1
Pc=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs(d,-c)))for f in graph(1,1,0,1)]);Qc=s.Matrix.hstack(*map(tensor_quad,[a*a,a*c,c*c+a*b]));Tc=s.Matrix([[1,0,0,0,0],[0,0,0,0,-1],[0,0,1,1,0]]);assert Qc*Tc==Pc and Tc[:,[0,4,2]].det()==-1
Pf=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs(d,-c)))for f in graph(0,0,0,1)]);Qf=s.Matrix.hstack(*map(tensor_quad,[a*a,a*c,c*c]));Tf=s.Matrix([[1,0,0,0,0],[0,0,0,0,-1],[0,0,1,1,0]]);assert Qf*Tf==Pf and Tf[:,[0,4,2]].det()==-1
print('K_FLAG_ALL_NORMALIZATIONS_AND_D0_PENCIL_C_F_REDUCTIONS_PASS')

previous=json.loads((ROOT/'certificates/scalar_quarter_real_cyclic_constraints_certificate.json').read_text());assert previous['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,D1 plane net,square flag U cap aV=<a²,a(c+d)>.','normal_model_count':10,'new_full_kernel_charts':7,'all_H_zero_count':7,'conclusion':'Every graph coefficient and every parameter boundary of the sum-direction square flag are excluded.','geometric_reductions':['Ku:t!=1 toD0,t=1 toplane pencil','Kuz:t=1 toC','Kz toF'],'dependencies':['scalar_quarter_real_cyclic_constraints','scalar_quarter_one_point_double_axis_net_complete','scalar_quarter_one_point_plane_pencil_excluded','scalar_quarter_one_point_curvilinear_net_complete','scalar_quarter_one_point_fat_net_complete'],'limitations':['Square-free D1 flags remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: the sum-direction square flag of the mixed-axis net is excluded')
