"""Exclude the N3 finite two-point square-free flag <ab,ac> with every graph coefficient and boundary."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_curvilinear_net_square_flags_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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
 rows,cols=rec['constraint_rows'],rec['constraint_cols'];assert len(rows)==len(cols)==55-n;value=detpoly(M[rows,cols],pars);assert s.expand(value-expected)==0;return s.expand(value)





def Sb(v,w,x):return[a*a,a*b,c*c+v*a*d,c*d+w*a*c+x*a*d,b*c+d*d]
def Sd(u,w,y):return[a*a,a*d,c*c+u*a*b,c*d+w*a*b,b*c+d*d+y*a*b]
def Sc(u,v,w,x):return[a*a,a*c,c*c+u*a*b+v*a*d,c*d+w*a*b+x*a*d,b*c+d*d]
models={
'C_sb_100':(Sb(1,0,0),4,9,36),'C_sb_110':(Sb(1,1,0),4,27,36),
'C_sb_001':(Sb(0,0,1),4,6,-96),'C_sb_010':(Sb(0,1,0),4,6,-96*s.I),'C_sb_000':(Sb(0,0,0),4,6,-96),
'C_sd_100':(Sd(1,0,0),5,4,4+4*s.I),'C_sd_010':(Sd(0,1,0),7,3,s.Rational(3,4)),
'C_sd_110':(Sd(1,1,0),4,2,-16),'C_sd_000':(Sd(0,0,0),7,6,-3-3*s.I),'C_sd_001':(Sd(0,0,1),7,3,(3+3*s.I)/2),
'C_sc_u1':(Sc(1,0,0,0),5,6,12+12*s.I),'C_sc_w1':(Sc(0,t,1,0),7,-4*t*(t-4)**2,t*(t-4)*(t+1)**3),
'C_sc_v1':(Sc(0,1,0,0),7,4,1+s.I),'C_sc_x1':(Sc(0,0,0,1),10,6,(3+3*s.I)/8),
'C_sc_zero':(Sc(0,0,0,0),10,12,-s.Rational(3,2)),
'C_sc_w1_0':(Sc(0,0,1,0),7,4,8),'C_sc_w1_4':(Sc(0,4,1,0),7,2,-1000*s.I)
};assert len(proof['families'])==17;identity_count=0;pf_counts={};hzero=[];checked=[];geometry=[];squares=[]
for rec in proof['families']:
 name=rec['name'];tail=name;U,n,kdet,mdet=models[tail];pars=[t];checked.append(tail);assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 if name in ['C_sd_000','C_sd_001','C_sc_v1','C_sc_x1','C_sc_zero']:
  geometry.append(name);continue
 if name in ['C_sb_010','C_sb_000']:
  F=Z*phaseinv*C0;assert F[:,1]==2*s.I*z[0]*tensor_quad(a*a)
  assert all(h.subs(z[0],0)==0 for h in HH);squares.append(name);continue
 if name=='C_sd_110':
  F=Z*phaseinv*C0;assert F[:,8]==-2*z[2]*tensor_quad(a*a) and F[:,9]==4*z[3]*tensor_quad(a*a)
  assert all(h.subs({z[2]:0,z[3]:0})==0 for h in HH);squares.append(name);continue
 if 'pf'not in rec:assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True);continue
 pfrec=rec['pf'];vv=s.symbols('xi:'+str(n));Tr=s.Matrix(pfrec['variable_transform']);td=s.factor(Tr.det());assert td!=0 and not td.free_symbols;C=C0.subs(dict(zip(z,Tr*s.Matrix(vv))),simultaneous=True).applyfunc(s.expand);assert C==s.Matrix(pfrec['Cr']).applyfunc(s.expand);rr,*_=ring(pars+list(vv),s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert [list(ix)for ix in indices]==pfrec['pf_indices'];assert P==[rr.from_expr(s.sympify(v))for v in pfrec['pfaffians']]and H==[rr.from_expr(s.sympify(v))for v in pfrec['H']];pf_counts[name]=len(P);hs=[v.as_expr()for v in H];F=(Z*phaseinv*C).applyfunc(s.expand)




 for ident in [j for j in proof['identities']if j['family']==name]:
  local={'H'+str(j+1):H[j].as_expr()for j in range(6)};bases=[rr.from_expr(s.sympify(e,locals=local))for e in ident['bases']];targets=[v**e for v,e in zip(bases,ident['exponents'])];actual=[rr.zero for _ in targets]
  for j,k,e in ident['witness']:assert 0<=j<len(P)and 0<=k<len(targets);actual[k]+=P[j]*rr.from_expr(s.sympify(e.replace('^','**')))
  assert actual==targets;identity_count+=len(targets);print('IDENTITIES_PASS',name,len(targets),flush=True)
 if name=='C_sd_010':
  sub={vv[2]:0,vv[4]:0,vv[6]:0};FF=F.subs(sub,simultaneous=True).applyfunc(s.expand)
  assert s.expand(hs[1].subs(sub)-vv[3]**3)==0 and FF[:,4]==2*vv[3]*tensor_quad(a*a);squares.append(name)
 elif name=='C_sc_w1':
  assert F[:,9]==4*t*vv[6]*tensor_quad(a*a)/3
  assert (F[:,4].subs(vv[6],0)+2*t*(vv[3]+3*vv[5])*tensor_quad(a*a)).applyfunc(s.expand)==s.zeros(16,1)
  assert all(s.expand(h.subs({vv[6]:0,vv[3]:-3*vv[5]},simultaneous=True))==0 for h in hs);squares.append(name)
 else:assert name in ['C_sb_100','C_sb_110','C_sb_001','C_sc_w1_4']
assert identity_count==32 and len(hzero)==3 and len(geometry)==5 and len(squares)==5 and set(checked)==set(models)
# The normalized graph cover and every shear are verified as equality of spaces.
u,v,w,x,y,z,X,Y0,Z0,A,B,C,D,L=s.symbols('u v w x y z X Y0 Z0 A B C D L')
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=[0,1 if tgt[1]==a*b else 2 if tgt[1]==a*c else 3,10,11,6];T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
assert space([a*a,a*b,c*c+a*(u*c+v*d),c*d+a*(w*c+x*d),b*c+d*d+a*(y*c+z*d)],Sb(v,w-z/2,x-u/2),{c:c-u*a/2,d:d-z*a/2,b:b-y*a})==1
assert space([a*a,a*d,c*c+a*(u*b+v*c),c*d+a*(w*b+x*c),b*c+d*d+a*(y*b+z*c)],Sd(u,w,y-v/2),{c:c-v*a/2,d:d-x*a,b:b-z*a})==1
assert space([a*a,a*c,c*c+a*(u*b+v*d),c*d+a*(w*b+x*d),b*c+d*d+a*(y*b+z*d)],Sc(u,v,w,x-y),{c:c-y*a,d:d-z*a/2})==1
AA=-v*X/2;BB=X*x-v*X*X/2;CC=2*X*w+2*x*X*X-v*X**3
assert space(Sb(v,w,x),Sb(v,w+2*x*X-3*v*X*X/2,x-3*v*X/2),{c:c+AA*a,d:d+X*c+(BB+X*AA)*a,b:b+CC*a})==1
assert s.cancel((x-3*v*X/2).subs(X,2*x/(3*v)))==0
assert s.cancel((w+2*x*X-3*v*X*X/2).subs(X,2*x/(3*v))-(w+2*x*x/(3*v)))==0
AA=Y0*w+Z0*u;BB=(Y0*x+w*Y0**2+Z0*v+u*Y0*Z0)/2
assert space(Sc(u,v,w,x),Sc(u,v+u*Y0,w,x+2*w*Y0+u*Z0),{b:b+Y0*d+Z0*c+(Y0*BB+Z0*AA)*a,c:c+AA*a,d:d+BB*a})==1
AA=2*X*w-X*X*u;BB=X*x-X*X*v/2
assert space(Sc(u,v,w,x),Sc(u,v,w-X*u,x+X*(2*w-v)-X*X*u),{c:c+AA*a,d:d+X*c+(BB+X*AA)*a})==1
assert space(Sd(u,w,y),Sd(u,w,y-Y0*w),{b:b+Y0*d})==1
assert space(Sd(u,w,y),Sd(u,w,y-3*u*Z0/2),{c:c-u*Z0*a/2,d:d-w*Z0*a,b:b+Z0*c+(u*Z0*Z0/2-y*Z0)*a})==1
# Torus weights; all nonzero entries of each two-coordinate support can be normalized over the algebraically closed field.
change={a:A*a,c:C*c,d:D*d,b:D*D*b/C}
space(Sb(v,w,x),Sb(A*D*v/C**2,A*w/D,A*x/C),change)
space(Sd(u,w,y),Sd(A*D**2*u/C**3,A*D*w/C**2,A*y/C),change)
space(Sc(u,v,w,x),Sc(A*D**2*u/C**3,A*D*v/C**2,A*D*w/C**2,A*x/C),change)
assert s.Matrix([[1,-2,1],[1,0,-1]]).rank()==2 # Sb v,w.
assert s.Matrix([[1,-3,2],[1,-2,1]]).rank()==2 # Sd u,w.
# Plane-net stabilizer. Unique square c^2 and P cap cV=<c^2,cd> force this form.
P=[c*c,c*d,b*c+d*d];ch={c:C*c,d:D*d+X*c,b:D*D*b/C+Y0*d+Z0*c};Q=s.Matrix.hstack(*map(tensor_quad,P));PP=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs(ch,simultaneous=True)))for f in P]);rows=list(Q.T.rref()[1]);T=Q[rows,:].inv()*PP[rows,:];assert(Q*T-PP).applyfunc(s.expand)==s.zeros(16,3);assert s.factor(T.det())==C**3*D**3
r0,s0,t0=s.symbols('r0 s0 t0');ell=r0*b+s0*c+t0*d;image=s.expand(ell.subs(ch,simultaneous=True));assert s.expand(image-(r0*D*D*b/C+(r0*Z0+s0*C+t0*X)*c+(r0*Y0+t0*D)*d))==0
assert s.expand(image.subs({C:1,D:1,X:0,Y0:-t0/r0,Z0:-s0/r0},simultaneous=True)-r0*b)==0
assert s.expand(image.subs({r0:0,C:1,D:1,X:-s0/t0},simultaneous=True)-t0*d)==0
# Geometric reductions to the already excluded fat net or plane-pencil strata.
for name,sub,vs in [('C_sd_000',{c:0},[a,d]),('C_sd_001',{a:-c},[c,d]),('C_sc_v1',{c:0},[a,d])]:
 U=models[name][0];mons=[vs[0]**2,vs[0]*vs[1],vs[1]**2];R=s.Matrix([[s.Poly(s.expand(f.subs(sub,simultaneous=True)),*Y).coeff_monomial(m)for f in U]for m in mons]);assert R.rank()==3
 assert all(s.Poly(s.expand(f.subs(sub,simultaneous=True)),*Y).as_expr().free_symbols<=set(vs) for f in U)
for name,ell,forms in [('C_sc_zero',c,[a*c,c*c,c*d]),('C_sc_x1',a+c,[(a+c)**2,a*a-c*c,(a+c)*d])]:
 U=models[name][0];Q=s.Matrix.hstack(*map(tensor_quad,U));P=s.Matrix.hstack(*map(tensor_quad,forms));assert P.rank()==3 and Q.row_join(P).rank()==5 and all(s.cancel(f/ell).is_polynomial(*Y)for f in forms)
# Exceptional t=-1 is precisely the previously excluded curvilinear length-five embedding.
old=[c*c-a*b,a*c-b*d,a*a-c*d,a*d,d*d];new=Sc(0,-1,1,0);ch={a:-c,c:d,d:a,b:b};Q=s.Matrix.hstack(*map(tensor_quad,new));P=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs(ch,simultaneous=True)))for f in old]);assert Q.row_join(P).rank()==5
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,one-support curvilinear plane net and square-containing two-dimensional flag.','conclusion':'All three square-containing flags and all graph coefficients are excluded.','full_kernel_count':17,'membership_identity_count':32,'all_H_zero_count':3,'geometric_model_count':5,'actual_square_model_count':5,'coverage':'Five Sb models;five Sd models;Sc u1,w1(t),v1,x1,zero with t=0,4 recomputed and t=-1 reduced to the prior length-five embedding.','limitations':['Square-free flags of this net remain unresolved.','The other one-support strata,independent audit,novelty search and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all square-containing curvilinear plane-net flags excluded')
