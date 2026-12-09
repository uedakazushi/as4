"""Exclude the one-point Gorenstein length-five edim-two embedding using its two commutator orbits."""
import json,gzip,math,sympy as s
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_edim2_length5_excluded';proof=json.loads(gzip.decompress((ROOT/'research_inputs'/f'{SLUG}_witness.json.gz').read_bytes()));a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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





def Vbc(tt,uu,vv,ww,xx,yy=0):return[a*b,a*(c-d),b*c+tt*a*a+uu*a*d,c*d+vv*a*a+ww*a*d,d*d+xx*a*a+yy*a*d]
def primitive(p):
 if not p:return p
 cc=p.coeffs();num=0;den=1
 for co in cc:num=math.gcd(num,int(co.numerator));den=math.lcm(den,int(co.denominator))
 return p*fmpq(den,num)
models=[('one_AG_edim2',[a*a,a*d,c*d,c*c-a*b,d*d-a*c],[t],10,800,5*s.I/16)];assert len(proof['families'])==1;identity_count=0;pf_counts={};hzero=[]
for rec,(tail,U,pars,n,kdet,mdet)in zip(proof['families'],models):
 name=tail;assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 if 'pf'not in rec:assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True);continue
 pfrec=rec['pf'];vv=s.symbols('xi:'+str(n));Tr=s.Matrix(pfrec['variable_transform']);td=s.factor(Tr.det());assert td!=0 and not td.free_symbols;C=C0.subs(dict(zip(z,Tr*s.Matrix(vv))),simultaneous=True).applyfunc(s.expand);assert C==s.Matrix(pfrec['Cr']).applyfunc(s.expand);ctx=fmpq_mpoly_ctx.get(list(map(str,pars+list(vv))))
 def fp(e):return fmpq_mpoly(str(e).replace('**','^'),ctx)
 CC=[[fp(v)for v in row]for row in C.tolist()];zero=ctx.constant(0);one=ctx.constant(1)
 @lru_cache(None)
 def pf(ix):
  if not ix:return one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[primitive(pf(ix))for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[primitive(sum((rad[j]*CC[j][5+k]for j in range(5)),zero))for k in range(6)];assert [list(ix)for ix in indices]==pfrec['pf_indices'];assert P==[fp(v)for v in pfrec['pfaffians']]and H==[fp(v)for v in pfrec['H']];pf_counts[name]=len(P)
 for ident in proof['identities']:
  tag=ident['name']
  if tag=='global_nil':generators=P;targets=[H[0]**2,H[3]**2,H[4]**2,H[5]**3]
  elif tag=='ac_chart':generators=P+[H[k]-(one if k==1 else zero)for k in range(6)];targets=[fp(vv[k])for k in [4,6,7,8]]
  else:
   assert tag=='ad_hom';generators=P+[H[k]for k in [0,1,3,4,5]];targets=[(fp(g)*H[2])**2 for g in [vv[6],vv[8],2*vv[4]+vv[7]]]
  actual=[zero for _ in targets]
  for j,k,e in ident['witness']:assert 0<=j<len(generators)and 0<=k<len(targets);actual[k]=actual[k]+generators[j]*fp(e)
  assert actual==targets;identity_count+=len(targets);print('IDENTITIES_PASS',tag,len(targets),flush=True)
 F=Z*phaseinv*C;hs=[s.sympify(h)for h in pfrec['H']]
 # ac: four vanishing coordinates suffice; xi3 is not needed.
 sub={vv[k]:0 for k in [4,6,7,8]};FF=F.subs(sub,simultaneous=True).applyfunc(s.expand)
 assert FF[:,3]==vv[2]*tensor_quad(a*a)
 assert s.expand(hs[1].subs(sub)+50*vv[2]**2*(vv[2]+vv[9]))==0
 # ad: three forced linear conditions, then exclude xi7=0 by a Pfaffian.
 sub={vv[6]:0,vv[8]:0,vv[4]:-vv[7]/2};FF=F.subs(sub,simultaneous=True).applyfunc(s.expand)
 assert FF[:,3]+s.I*vv[7]*K[2]==tensor_quad(vv[2]*a*a+2*vv[7]*a*d)
 hz=[s.factor(h.subs(sub,simultaneous=True).subs(vv[7],0))for h in hs]
 assert hz[1]==-50*vv[2]**2*(vv[2]+vv[9]) and hz[2]==-25*vv[2]**2*vv[3]
 target=125*vv[2]**2*(vv[2]**2+8*vv[2]*vv[9]+8*vv[9]**2)
 ps=[s.expand(s.sympify(p).subs(sub,simultaneous=True).subs(vv[7],0))for p in pfrec['pfaffians']]
 assert s.expand(target)in ps and s.expand(target.subs(vv[9],-vv[2]))==125*vv[2]**4
 # Actual commutator and the symmetric column give a two-cycle for xi7!=0.
 e0=s.Matrix([1,0,0,0]);ed=s.Matrix([vv[2]/(2*vv[7]),0,0,1]);Q=FF[:,3]+s.I*vv[7]*K[2]
 assert(s.kronecker_product(e0,ed)-Q/(2*vv[7])-K[2]/2).applyfunc(s.cancel)==s.zeros(16,1)
 assert(s.kronecker_product(ed,e0)-Q/(2*vv[7])+K[2]/2).applyfunc(s.cancel)==s.zeros(16,1)
assert identity_count==11
# Stabilizer shear acts transitively on the nonzero-ac commutator directions.
L,r0,s0=s.symbols('L r0 s0');change={a:a,b:b+L*L*c,c:c+L*d,d:d-L*a};U=models[0][1];B=s.Matrix.hstack(*map(tensor_quad,U));A=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(change,simultaneous=True)))for q in U]);rows=list(B.T.rref()[1]);T=(B[rows,:].inv()*A[rows,:]).applyfunc(s.expand);assert B*T==A and T.det()==1
G=s.Matrix([[s.Poly(change[y],*Y).coeff_monomial(x)for y in Y]for x in Y]);assert G.det()==1
assert(s.kronecker_product(G,G)*(r0*K[1]+s0*K[2])-r0*K[1]-(r0*L+s0)*K[2]).applyfunc(s.expand)==s.zeros(16,1)
assert s.cancel((r0*L+s0).subs(L,-s0/r0))==0
# The two commutator orbits are ac (r0!=0) and ad (r0=0,s0!=0).
# A nonzero H_ac can be normalized to 1 by scaling the top tensor over the algebraically closed field.
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,U=<a²,ad,cd,c²-ab,d²-ac>.','conclusion':'All AS candidates are excluded. Together with the preceding reduction, both square-containing flags of the fat3 plane net are excluded.','full_kernel_count':1,'kernel_dimension':10,'pfaffian_count':140,'polynomial_identity_count':11,'identity_groups':{'global_nil':4,'ac_normalized_chart':4,'ad_homogeneous_chart':3},'coverage':'The full stabilizer shear covers both possible commutator directions; all nonzero and zero coordinate boundaries are handled.','limitations':['Other one-support plane nets and square-free fat-net flags remain incomplete.','Independent audit,novelty search and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: edim-two length-five model excluded in both commutator orbits')
