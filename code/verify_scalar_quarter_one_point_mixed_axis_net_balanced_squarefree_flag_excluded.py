"""Exact all-parameter exclusion for scalar quarter one point double axis net transverse bd excluded."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_mixed_axis_net_balanced_squarefree_flag_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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
from verify_scalar_large_commutators import INDEX,WORDS
k=s.Symbol('k');perm=[INDEX[(word[::-1])[1:]+(word[::-1])[:1]]for word in WORDS];phinv=[s.Integer(1)]*5+[s.I]*6;colphase=s.diag(*[phinv[j]*phinv[l]for j,l in ij])
def constraint_minor(M,rec,pars,expected,n):
 if 'real_constraint_rows'in rec:
  Mp=M*colphase;bar=Mp.applyfunc(lambda e:s.expand(e).xreplace({s.I:-s.I}));RR=((Mp+bar)/2).applyfunc(s.expand);assert(Mp-RR+s.I*RR[perm,:]).applyfunc(s.expand)==s.zeros(256,55);rows,cols=rec['real_constraint_rows'],rec['real_constraint_cols'];assert len(rows)==len(cols)==55-n;val=ordered_det(RR[rows,cols],pars);assert s.expand(val-expected)==0
 else:minor(M,rec,pars,expected,n)
p0,q0,r0=s.symbols('p0 q0 r0')
def V(t,v,w,x,y):return[a*(c-d),a*(b+c+d),c*c+t*a*a,d*d+v*a*a+w*a*c,b*(c+d)+x*a*a+y*a*c]
modeldata=[('D1_mix_A',V(p0,q0,1,r0,0)),('D1_mix_AZ',V(p0,q0,1,-4*p0,0)),('D1_mix_AF',V(p0,q0,1,4*(p0-q0)**2,0)),('D1_mix_B',V(p0,p0+1,0,-4*p0,q0)),('D1_mix_B0',V(p0,p0+1,0,-4*p0,0)),('D1_mix_C',V(p0,p0,0,q0,1)),('D1_mix_D',V(p0,p0,0,1-4*p0,0))]
metadata={'D1_mix_A': (1, '2', '(4*p0 + r0)**2*(4*p0**2 - 8*p0*q0 + 4*q0**2 - r0)/16384'), 'D1_mix_AZ': (3, '8', 'p0**2/16384 - p0*q0/8192 + p0/16384 + q0**2/16384'), 'D1_mix_AF': (2, '4', '(4*p0 - 4*q0 - 1)*(p0**2 - 2*p0*q0 + p0 + q0**2)**2/1024'), 'D1_mix_B': (1, '2', 'q0**2/4096'), 'D1_mix_B0': (3, '8', '-1/2048'), 'D1_mix_C': (5, '32', '1/65536'), 'D1_mix_D': (5, '8', '-1/16384')}
models={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U in modeldata}
assert len(proof['families'])==7
hzero=[];checked=[]
for rec in proof['families']:
 name=rec['name'];tail=name;U,n,kdet,mdet=models[tail];pars=[p0,q0,r0];checked.append(tail);assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;constraint_minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True)
assert len(hzero)==7 and set(checked)==set(models)
a,b,c,d=Y;t,u,v,w,x,y,X,A,C=s.symbols('t u v w x y X A C')
def V(t,v,w,x,y):return[a*(c-d),a*(b+c+d),c*c+t*a*a,d*d+v*a*a+w*a*c,b*(c+d)+x*a*a+y*a*c]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.cancel)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
full=[a*(c-d),a*(b+c+d),c*c+t*a*a+u*a*c,d*d+v*a*a+w*a*c,b*(c+d)+x*a*a+y*a*c]
assert space(full,V(t-u*u/4,v+u*u/4-w*u/2,w-u,x-u*u-y*u/2,y+4*u),{c:c-u*a/2,d:d-u*a/2,b:b+u*a})==1
assert space(V(t,v,w,x,y),V(t,v,w,x+X*(v-t),y+X*w),{b:b+X*(c-d)})==1
space(V(t,v,w,x,y),V(A*A*t/C**2,A*A*v/C**2,A*w/C,A*A*x/C**2,A*y/C),{a:A*a,b:C*b,c:C*c,d:C*d})
assert [s.expand(f.subs({a:1,b:-2*c,d:c}))for f in V(t,v,w,x,y)[2:]]==[c*c+t,c*c+v+w*c,-4*c*c+x+y*c]
# Subtract first equation from second, and add four times the first to the third.
assert s.expand((c*c+v+w*c)-(c*c+t))==v-t+w*c
assert s.expand((-4*c*c+x+y*c)+4*(c*c+t))==x+4*t+y*c
print('MIXED_FLAG_NORMALIZATION_ACTIONS_AND_BASE_EQUATIONS_PASS')
p0,q0,r0=s.symbols('p0 q0 r0');U=V(p0,q0,1,r0,0);T=V(q0-s.Rational(1,4),p0+s.Rational(1,4),1,r0+4*(p0-q0)+1,0);det=space(U,T,{a:-a,b:b+4*(c-d)-a,c:d+a/2,d:c+a/2});print('REFLECTION_SPACE_DET',det)
D=p0-q0;newD=-D-s.Rational(1,2);assert s.expand((r0+4*D+1-4*newD**2).subs(r0,4*D**2))==0
old=D*D+p0;new=newD*newD+q0-s.Rational(1,4);assert s.expand(new-old)==0
assert s.expand((4*newD-1).subs(p0,q0+s.Rational(1,4)))==-4
print('AF_BOUNDARY_ALL_ADMISSIBLE_POINTS_COVERED_BY_TWO_CHARTS_PASS')

J=(p0-q0)**2+p0;Z0=4*p0+r0;F0=4*(p0-q0)**2-r0;assert s.expand(Z0+F0-4*J)==0
assert s.expand((4*(p0-q0)-1)+(4*(-(p0-q0)-s.Rational(1,2))-1))==-4
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point support,D1 plane net,U cap aV=<a(c-d),a(b+c+d)>.','normal_model_count':4,'new_full_kernel_charts':7,'all_H_zero_count':7,'conclusion':'Every graph coefficient and every admissible boundary of this mixed square-free flag are excluded.','boundary_cover':'A zero factors sum to4J;the AZ/AF intersection is geometrically inadmissible;AF reflected minors have coprime linear factors.','limitations':['The remaining direction family W=<b,c+kd> is unresolved.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: the balanced square-free flag of the mixed-axis net is excluded')
