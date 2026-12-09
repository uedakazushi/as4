"""Exclude the N3 square flag <a²,a(c+d)> with every graph coefficient and boundary."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_third_net_mixed_cd_square_flag_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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

from exact_multivariate_hilbert import hilbert
from exact_gaussian_hilbert import GaussianField
s0,u0=s.symbols('s0 u0')
def Gcd(ss,tt,uu):return[a*a,a*(c+d),b*c,c*d+ss*a*b+tt*a*d,d*d+uu*a*b]
models=[('N3_square_cd',Gcd(s0,t,u0),[s0,t,u0],4,1,16*s0**3*(s0+u0)),('N3_cd_1_0_-1',Gcd(1,0,-1),[t],5,32,4+4*s.I),('N3_cd_0_0_1',Gcd(0,0,1),[t],7,128,(1-s.I)/4),('N3_cd_0_1_0',Gcd(0,1,0),[t],7,1,(1-s.I)/2)];assert len(proof['families'])==4;identity_count=0;pf_counts={};hilbert_reports={};aa=s.zeros(16,1);aa[0]=1
for rec,(name,U,pars,n,kdet,mdet)in zip(proof['families'],models):
 assert rec['name']==name and all(s.expand(s.sympify(v)-e)==0 for v,e in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 if name=='N3_square_cd':
  expected=[0,-16*z[2]*(s0+u0)*(z[2]-z[3])**2,-8*(s0+u0)*(z[2]-z[3])**2*(3*z[2]-z[3]),0,0,0];assert all(s.expand(v-e)==0 for v,e in zip(HH,expected));F=(Z*phaseinv*C0).applyfunc(s.expand);assert(F[:,2]-2*(s0+u0)*(z[2]-z[3])*aa).applyfunc(s.expand)==s.zeros(16,1);print('GENERIC_ACTUAL_SQUARE_PASS',flush=True);continue
 if name=='N3_cd_1_0_-1':assert HH==[0]*6;print('BOUNDARY_ALL_H_ZERO_PASS',flush=True);continue
 pfrec=rec['pf'];vv=s.symbols('xi:'+str(n));Tr=s.Matrix(pfrec['variable_transform']);td=s.factor(Tr.det());assert td!=0 and not td.free_symbols;C=C0.subs(dict(zip(z,Tr*s.Matrix(vv))),simultaneous=True).applyfunc(s.expand);assert C==s.Matrix(pfrec['Cr']).applyfunc(s.expand);rr,*_=ring(vv,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert [list(ix)for ix in indices]==pfrec['pf_indices'];assert P==[rr.from_expr(s.sympify(v))for v in pfrec['pfaffians']]and H==[rr.from_expr(s.sympify(v))for v in pfrec['H']];pf_counts[name]=len(P);hs=[v.as_expr()for v in H];F=(Z*phaseinv*C).applyfunc(s.expand)
 targets=[h*h for h in H]if name=='N3_cd_0_0_1'else[(rr.from_expr(g)*h)**2 for g in[vv[6],vv[3],vv[2]+vv[4]]for h in H]+[H[2]**2];actual=[rr.zero for _ in targets]
 for j,k,e in rec['witness']:assert 0<=j<len(P)and 0<=k<len(targets);actual[k]+=P[j]*rr.from_expr(s.sympify(e.replace('^','**')))
 assert actual==targets;identity_count+=len(targets)
 if name=='N3_cd_0_1_0':
  sub={vv[6]:0,vv[3]:0,vv[2]:-vv[4]};hh=[s.expand(v.subs(sub,simultaneous=True))for v in hs];A=-vv[5]*(vv[0]*vv[1]+vv[1]*vv[4]+vv[4]**2);expected=[0,A,-2*vv[0]*(vv[1]+vv[4])*vv[5],0,0,A];assert all(s.expand(v-e)==0 for v,e in zip(hh,expected))
  for label,extra,vs in [('A',{vv[0]:0},[vv[1],vv[4],vv[5]]),('B',{vv[1]:-vv[4]},[vv[0],vv[4],vv[5]])]:
   FF=F.subs(sub|extra,simultaneous=True).applyfunc(s.expand);assert not(FF.free_symbols-set(vs));field=GaussianField(vs);relations=[[(k//4,k%4,field.from_sympy(v))for k,v in enumerate(FF[:,j])if v!=0]for j in range(11)];dims,rep=hilbert(relations,field,3);assert dims==[1,4,10,22];hilbert_reports[label]=dims
 print('FULL_KERNEL_PFAFFIANS_BOUNDARY_PASS',name,len(P),flush=True)
assert identity_count==25
# Exact full graph normalization and residual plane shear.
P,V,S,T,Uc,Zc,X,al,be=s.symbols('P V S T Uc Zc X al be');base=[a*a,a*(c+d),b*c+P*a*b+V*a*d,c*d+S*a*b+T*a*d,d*d+Uc*a*b+Zc*a*d];rows=[0,2,6,11,15]
def equiv(source,target,sub):
 ZZ=s.Matrix.hstack(*map(tensor_quad,target));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(v.subs(sub,simultaneous=True)))for v in source]);TT=(ZZ[rows,:].inv()*ZT[rows,:]).applyfunc(s.cancel);assert(ZZ*TT-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(TT.det())==1

equiv(base,Gcd(S,T-P+Zc/2,Uc),{c:c-P*a,b:b+V*a,d:d-Zc*a/2});base=Gcd(s0,t,u0);equiv(base,Gcd(s0,t+(4*s0+u0)*X/2,u0),{b:b+X*d-X*(t+s0*X+u0*X/2)*a,c:c+s0*X*a,d:d-u0*X*a/2})
scaled=Gcd(al*be*s0,al*t,al*be*u0);assert all(s.cancel(v.subs({a:al*a,b:be*b},simultaneous=True)-fac*e)==0 for v,e,fac in zip(base,scaled,[al*al,al,be,1,1]));assert s.cancel((t+(4*s0+u0)*X/2).subs(X,-2*t/(4*s0+u0)))==0;assert s.expand((4*s0+u0).subs(u0,-s0))==3*s0
# The only four boundary normal forms are s0u1,s1u-1,su0t0,su0t1.
assert s.cancel((al*be*u0).subs({al:1,be:1/u0},simultaneous=True))==1;assert s.cancel((al*be*s0).subs({al:1,be:1/s0},simultaneous=True))==1;assert s.cancel((al*t).subs(al,1/t))==1
# The zero form is exactly the previously excluded E010 under a/d interchange.
equiv(Gcd(0,0,0),[a*a,a*c,b*c,c*d+a*d,d*d],{a:d,d:a})
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,N3=<bc,cd,d²>,square flag U intersect aV=<a²,a(c+d)>.','conclusion':'All graph coefficients and all rank-jump boundaries are excluded.','full_polynomial_kernel_count':4,'polynomial_identity_count':identity_count,'pfaffian_counts':pf_counts,'hilbert_lower_bounds':hilbert_reports,'coverage':'Generic s(s+u)!=0 by an actual square;four boundary models by one H-zero kernel,six H-square identities,an exact change to330 E010,and nineteen identities plus two all-fiber A3>=22 bounds.','limitations':['Independent audit and novelty search remain pending.','The N3 b and d square flags,all square-free flags,and other global strata remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: mixed c+d square flag excluded')
