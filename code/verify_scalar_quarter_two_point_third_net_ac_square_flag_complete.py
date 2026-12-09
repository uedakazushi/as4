"""Complete the N3 square flag <a²,ac>, retaining exactly the classified Ore model."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_third_net_ac_square_flag_complete';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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
p0,s0,u0=s.symbols('p0 s0 u0')
def Gc(p,ss,tt,uu):return[a*a,a*c,b*c+p*a*d,c*d+ss*a*b+tt*a*d,d*d+uu*a*b]
models=[('N3_square_c',Gc(p0,s0,t,u0),[p0,s0,t,u0],5,1,(-2+2*s.I)*s0**5*u0),('N3_square_c_u0',Gc(p0,s0,t,0),[p0,s0,t],5,1,-4*s.I*s0**6),('N3_c_001',Gc(0,0,0,1),[t],10,1024,(1+s.I)/128),('N3_c_010',Gc(0,0,1,0),[t],7,1,(1-s.I)/2),('N3_c_011',Gc(0,0,1,1),[t],7,128,(1-s.I)/4),('N3_c_101',Gc(1,0,0,1),[t],10,1024,(-1+s.I)/128)]
identity_count=0;nonzero_count=0;hilbert_reports={};aa=s.zeros(16,1);aa[0]=1;dd=s.zeros(16,1);dd[15]=1
for rec,(name,U,pars,n,kdet,mdet)in zip(proof['families'],models):
 assert rec['name']==name and all(s.expand(s.sympify(v)-e)==0 for v,e in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 if name.startswith('N3_square_'):
  def pf4(ix):
   j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
  rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];assert [s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]==[0]*6;print('GENERIC_ALL_H_ZERO_PASS',name,flush=True);continue
 pfrec=rec['pf'];vv=s.symbols('xi:'+str(n));Tr=s.Matrix(pfrec['variable_transform']);td=s.factor(Tr.det());assert td!=0 and not td.free_symbols;C=C0.subs(dict(zip(z,Tr*s.Matrix(vv))),simultaneous=True).applyfunc(s.expand);assert C==s.Matrix(pfrec['Cr']).applyfunc(s.expand);rr,*_=ring(vv,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert [list(ix)for ix in indices]==pfrec['pf_indices'];assert P==[rr.from_expr(s.sympify(v))for v in pfrec['pfaffians']]and H==[rr.from_expr(s.sympify(v))for v in pfrec['H']];hs=[v.as_expr()for v in H];F=(Z*phaseinv*C).applyfunc(s.expand)
 def checklift(sub,targets,entries):
  global identity_count,nonzero_count
  vs=[v for v in vv if v not in sub];rk,*_=ring(vs,s.QQ);PK=[rk.from_expr(s.expand(v.as_expr().subs(sub,simultaneous=True)))for v in P];TK=[rk.from_expr(s.expand(v.subs(sub,simultaneous=True)))for v in targets];actual=[rk.zero for _ in TK]
  for j,k,e in entries:assert 0<=j<len(PK)and 0<=k<len(TK);actual[k]+=PK[j]*rk.from_expr(s.sympify(e.replace('^','**')))
  assert actual==TK;identity_count+=len(TK);nonzero_count+=sum(bool(v)for v in TK)
 def hilbert_family(label,sub,pars,degree,expected):
  FF=F.subs(sub,simultaneous=True).applyfunc(s.expand);assert not(FF.free_symbols-set(pars));field=GaussianField(pars);relations=[[(k//4,k%4,field.from_sympy(v))for k,v in enumerate(FF[:,j])if v!=0]for j in range(11)];dims,report=hilbert(relations,field,degree);assert dims==expected;hilbert_reports[label]=dims;return FF
 if name=='N3_c_001':
  gs=[vv[j]for j in[1,3,4,5,6,8,9]];targets=[hs[j]**e for j,e in[(0,2),(1,4),(3,2),(4,2),(5,3)]]+[(g*hs[2])**e for g,e in zip(gs,[2,2,2,2,2,2,1])];checklift({},targets,rec['witness']);sub=dict.fromkeys(gs,0);assert[s.expand(v.subs(sub))for v in hs]==[0,0,-vv[7]**3,0,0,0];assert(F[:,2].subs(sub)-vv[7]*aa).applyfunc(s.expand)==s.zeros(16,1)
 elif name=='N3_c_010':
  targets=[(g*h)**2 for g in[vv[5],vv[6],vv[3]*vv[4]]for h in hs]+[hs[3]**2];checklift({},targets,rec['witness']);sub={vv[5]:0,vv[6]:0};hh=[s.expand(v.subs(sub))for v in hs];expected=[-vv[1]*vv[2]**2,vv[0]*vv[1]*vv[4],(vv[2]+2*vv[4])*vv[1]*vv[3],-vv[1]*vv[2]*vv[4],0,0];assert all(s.expand(v-e)==0 for v,e in zip(hh,expected));assert(F[:,2].subs(sub|{vv[4]:0})-2*vv[2]*aa).applyfunc(s.expand)==s.zeros(16,1);assert(F[:,3].subs(sub|{vv[2]:0,vv[3]:0})-2*vv[1]*dd).applyfunc(s.expand)==s.zeros(16,1)
 elif name=='N3_c_011':
  checklift({},[(vv[5]*h)**e for h,e in zip(hs,[1,2,1,1,1,1])],rec['witness']);hh=[s.expand(v.subs(vv[5],0))for v in hs];assert all(v.subs(vv[6],0)==0 for v in hh)and all(hh[j]==0 for j in[0,3,4,5]);sub={vv[5]:0,vv[6]:1};checklift(sub,[vv[1]*(2*vv[1]-1)*hs[j]for j in[1,2]],rec['charts']['mid']);checklift(sub|{vv[1]:0},[vv[3],vv[4]],rec['charts']['zero']);assert(F[:,2].subs(sub|{vv[1]:0,vv[3]:0,vv[4]:0})-aa).applyfunc(s.expand)==s.zeros(16,1);checklift(sub|{vv[1]:s.Rational(1,2)},[2*vv[3]-1,vv[2]-3*vv[4]],rec['charts']['half']);x,y=s.symbols('x y');fam=sub|{vv[0]:x,vv[1]:s.Rational(1,2),vv[3]:s.Rational(1,2),vv[4]:y,vv[2]:3*y};hilbert_family('c011_half',fam,[x,y],4,[1,4,10,20,42])
 else:
  checklift({},[(g*h)**2 for g in[vv[4],vv[6],vv[9]]for h in hs],rec['charts']['global']);base={vv[4]:0,vv[6]:0,vv[9]:0};sub=base|{vv[8]:1};gs=[vv[7]+5,3*vv[2]+19*vv[3],3*vv[1]+2,34*vv[3]**2+3*vv[0]-26*vv[5]];checklift(sub,[g*h for g in gs for h in hs],rec['charts']['open']);y,z=s.symbols('y z');fam=base|{vv[8]:1,vv[7]:-5,vv[2]:-s.Rational(19,3)*y,vv[1]:-s.Rational(2,3),vv[3]:y,vv[5]:z,vv[0]:(26*z-34*y*y)/3};hilbert_family('c101_open',fam,[y,z],4,[1,4,10,20,37])
  sub=base|{vv[8]:0};hh=[s.expand(v.subs(sub))for v in hs];expected=[0,vv[7]*((2*vv[1]+vv[7])*vv[5]-2*vv[3]*(vv[2]+3*vv[3])),-vv[7]**2*(2*vv[1]+vv[7]),0,0,0];assert all(s.expand(v-e)==0 for v,e in zip(hh,expected));sub=sub|{vv[7]:1};checklift(sub,[vv[1]*(2*vv[1]+1)*hs[j]for j in[1,2]],rec['charts']['closed']);checklift(sub|{vv[1]:0},[vv[3],vv[5]],rec['charts']['zero']);assert(F[:,2].subs(sub|{vv[1]:0,vv[3]:0,vv[5]:0})-aa).applyfunc(s.expand)==s.zeros(16,1);checklift(sub|{vv[1]:-s.Rational(1,2)},[(vv[2]+vv[3])*hs[1]],rec['charts']['half']);assert s.expand(hs[2].subs(sub|{vv[1]:-s.Rational(1,2)}))==0;x,y,z=s.symbols('x y z');fam=base|{vv[8]:0,vv[7]:1,vv[1]:-s.Rational(1,2),vv[2]:-y,vv[3]:y,vv[0]:x,vv[5]:z};hilbert_family('c101_closed',fam,[x,y,z],3,[1,4,10,22])
 print('FULL_BOUNDARY_MODEL_EXCLUDED_PASS',name,len(P),flush=True)
# Every original graph coefficient is included, with all zero/nonzero normalization branches.
P,V,S,T,Uc,Zc,X,al,be,ga=s.symbols('P V S T Uc Zc X al be ga');base=[a*a,a*c,b*c+P*a*b+V*a*d,c*d+S*a*b+T*a*d,d*d+Uc*a*b+Zc*a*d];target=Gc(V,S,T-P,Uc);rows=[0,2,6,11,15]
def equiv(source,target,sub):
 ZZ=s.Matrix.hstack(*map(tensor_quad,target));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(v.subs(sub,simultaneous=True)))for v in source]);TT=(ZZ[rows,:].inv()*ZT[rows,:]).applyfunc(s.cancel);assert(ZZ*TT-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(TT.det())==1

equiv(base,target,{c:c-P*a,d:d-Zc*a/2});base=Gc(p0,s0,t,u0);target=Gc(p0-X*t-s0*X*X,s0,t+2*s0*X,u0);equiv(base,target,{b:b+X*d,c:c+s0*X*a,d:d-u0*X*a/2})
scaled=Gc(al*p0/(be*ga),al*be*s0/ga,al*t/ga,al*be*u0);assert all(s.cancel(v.subs({a:al*a,b:be*b,c:ga*c},simultaneous=True)-fac*e)==0 for v,e,fac in zip(base,scaled,[al*al,al*ga,be*ga,ga,1]));assert s.expand((p0-X*t).subs(X,p0/t))==0;assert s.Matrix([[1,-1,-1],[1,1,0]]).rank()==2
# The six constants when s=0 are exhaustive; c000 is classified by329 and c100 excluded by328.
assert s.cancel((al*t/ga).subs({al:1,ga:t},simultaneous=True))==1;assert s.cancel((al*be*u0).subs({al:1,be:1/u0},simultaneous=True))==1;assert s.cancel((al*p0/(be*ga)).subs({al:1,ga:p0/be},simultaneous=True))==1
assert identity_count==90
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,plane net N3=<bc,cd,d²>,square flag U intersect aV=<a²,ac>.','classification':'Exactly the Ore-model classes O2(P,Q),O1(h),O0 from329;all other graph coefficients and boundaries excluded.','full_polynomial_kernel_count':6,'polynomial_identity_slots':identity_count,'nonzero_polynomial_identity_count':nonzero_count,'hilbert_lower_bounds':hilbert_reports,'coverage':'All six original graph coefficients;two s!=0 kernels including u=0;all six s=0 constants,using328 and329 for c100/c000.','limitations':['Independent audit and novelty search remain pending.','The other N3 square flags and square-free flags,plane-intersection dimension1,one-point support,and other global strata remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: third-net ac square flag completely classified')
