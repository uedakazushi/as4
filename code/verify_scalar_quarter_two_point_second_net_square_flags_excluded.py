"""All square-containing flags of N2, with exact boundary and square certificates."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_second_net_square_flags_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,p0,s0,u0,t=s.symbols('q p0 s0 u0 t');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
def G(qq,pp,ss,uu):return[a*a,a*(b+qq*c),b*c+pp*a*d,d*(b-c)+ss*a*c,d*d+uu*a*c]
def J(pp,ss,tt,uu):return[a*a,a*(b+c),b*c+pp*a*d,d*(b-c)+ss*a*c+tt*a*d,d*d+uu*a*c]
def L(ss,tt,uu):return[a*a,a*(b+c+d),b*c,d*(b-c)+ss*a*c+tt*a*d,d*d+uu*a*c]
def E(pp,qq,ss):return[a*a,a*d,b*c,d*(b-c)+pp*a*c,d*d+qq*a*b+ss*a*c]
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
models=[
 ('general',G(q,p0,s0,u0),[q,p0,s0,u0],1,q,-512*s.I*q**3*u0*(q+1)**4),
 ('u0',G(q,p0,s0,0),[q,p0,s0],2,q*q*s0*s0*(q+1)**2,-256*q**3*s0*s0*(q+1)**2),
 ('su0',G(q,p0,0,0),[q,p0],2,q*q,-256*s.I*q**4*(q+1)**3),
 ('q0',G(0,p0,s0,u0),[p0,s0,u0],3,1,32*s0*u0**3),
 ('q0s0',G(0,p0,0,u0),[p0,u0],3,1,32*s.I*u0**3),
 ('q0u0',G(0,p0,1,0),[p0],4,1,-16*s.I),
 ('q0su0',G(0,p0,0,0),[p0],4,1,16),
 ('qminus1',G(-1,p0,s0,u0),[p0,s0,u0],3,1,-32*s0*s0*u0*u0),
 ('qm1s0',G(-1,p0,0,u0),[p0,u0],5,32*u0**5,(4-4*s.I)*u0**4),
 ('qm1u0',G(-1,p0,s0,0),[p0,s0],3,1,64*s.I*s0**4),
 ('qm1su0',G(-1,p0,0,0),[p0],5,1,8+8*s.I),
 ('q1',J(p0,s0,t,u0),[p0,s0,t,u0],1,1,-8192*s.I*u0),
 ('q1u0',J(p0,s0,t,0),[p0,s0,t],2,4*s0*s0,-1024*s0*s0),
 ('q1su0',J(p0,0,t,0),[p0,t],2,1,(-1024+1024*s.I)*t),
 ('bcd',L(s0,t,u0),[s0,t,u0],1,1,8192*s.I*u0),
 ('bcdu0',L(s0,t,0),[s0,t],2,4*s0*s0,1024*s0*s0),
 ('bcdsu0',L(0,t,0),[t],2,1,(1024-1024*s.I)*t),
 ('bcdstu0',L(0,0,0),[p0],2,1,2048),
 ('d',E(p0,q,s0),[p0,q,s0],5,(6*(q+s0))**5,24*s.I*q**3*(q+s0)),
 ('dq0',E(p0,0,s0),[p0,s0],5,(6*s0)**5,(12-12*s.I)*s0**4),
 ('dsum0',E(p0,q,-q),[p0,q],5,32,(8+8*s.I)*q**6),
 ('dqs0',E(p0,0,0),[p0],7,1,-4*s.I)];assert len(proof['families'])==22
zero_count=0;identity_count=0
for rec,(name,U,pars,n,kdet,mdet)in zip(proof['families'],models):
 assert rec['name']==name and all(s.expand(s.sympify(v)-w)==0 for v,w in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec['patches'][0]if name in['su0','q0s0','qm1s0','qm1su0','d']else rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for value,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=value;T[k,j]=-value
 C=(phase*T*phase).applyfunc(s.expand);assert C==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[s.expand(sum(rad[j]*C[j,5+k]for j in range(5)))for k in range(6)]
 if name=='q0su0':
  assert all(h.subs(z[1],0)==0 for h in H);assert (Z*phaseinv*C)[:,3]==2*s.I*z[1]*tensor_quad(d*d);print('FULL_SOURCE_ACTUAL_SQUARE_PASS',flush=True)
 elif name=='q0u0':
  pfrec=rec['pf'];vv=s.symbols('u:4');Tr=s.Matrix(pfrec['variable_transform']).applyfunc(s.sympify);assert s.factor(Tr.det())!=0 and not s.factor(Tr.det()).free_symbols;Cr=C.subs(dict(zip(z,Tr*s.Matrix(vv))),simultaneous=True).applyfunc(s.expand);assert Cr==s.Matrix(pfrec['Cr']);assert [Cr[j,k]for j,k in pfrec['real_coordinate_indices']]==list(vv)
  rr,*_=ring([p0]+list(vv),s.QQ);CC=[[rr.from_expr(e)for e in row]for row in Cr.tolist()]
  @lru_cache(None)
  def pf(ix):
   if not ix:return rr.one
   return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
  indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[pf(ix).primitive()[1]for ix in indices];radp=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[sum((radp[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert len(P)==56 and [list(ix)for ix in indices]==pfrec['pf_indices'];assert P==[rr.from_expr(s.sympify(e))for e in pfrec['pfaffians']] and HH==[rr.from_expr(s.sympify(e))for e in pfrec['H']];actual=[rr.zero for _ in range(5)]
  for j,k,expr in rec['witness']:assert 0<=j<len(P)and 0<=k<5;actual[k]+=P[j]*rr.from_expr(s.sympify(expr.replace('^','**')))
  assert actual==[h*h for h in HH[:5]] and HH[5]==0;identity_count+=5;print('FIVE_PFAFFIAN_SQUARE_IDENTITIES_PASS',flush=True)
 else:assert H==[0]*6;zero_count+=1
 print('FULL_KERNEL_AND_OBSTRUCTION_PASS',name,n,flush=True)
assert zero_count==20 and identity_count==5
# Plane stabilizer and complete graph normalizations, all as invertible space equalities.
BB,DD,XX,al,de=s.symbols('BB DD XX al de');g={b:BB*b+XX*d,c:BB*c-XX*d,d:DD*d};net=[b*c,d*(b-c),d*d];images=[BB*BB*net[0]-BB*XX*net[1]-XX*XX*net[2],BB*DD*net[1]+2*DD*XX*net[2],DD*DD*net[2]];assert all(s.expand(v.subs(g,simultaneous=True)-w)==0 for v,w in zip(net,images))
P,V,S,T,Uc,Zc=s.symbols('P V S T Uc Zc');beta,gamma,delta=s.symbols('beta gamma delta')
def equiv(U,V,subs):
 ZS=s.Matrix.hstack(*map(tensor_quad,V));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(v.subs(subs,simultaneous=True)))for v in U]);symbols=set().union(*(v.free_symbols for v in V))-set(Y);point={v:0 for v in symbols};point[q]=2;rows=list(ZS.subs(point).T.rref()[1]);assert len(rows)==5;Q=(ZS[rows,:].inv()*ZT[rows,:]).applyfunc(s.cancel);assert(ZS*Q-ZT).applyfunc(s.cancel)==s.zeros(16,5)and s.cancel(Q.det())==1
orig=[a*a,a*(b+q*c),b*c+P*a*c+V*a*d,d*(b-c)+S*a*c+T*a*d,d*d+Uc*a*c+Zc*a*d];gg=(T-P)/(1-q);equiv(orig,G(q,V,S+(q+1)*Zc/2,Uc),{b:b+(gg-T)*a,c:c+gg*a,d:d-Zc*a/2})
equiv([v.subs(q,1)for v in orig],J(V,S+Zc,T-P,Uc),{b:b-P*a,d:d-Zc*a/2})
orig2=list(orig);orig2[1]=a*(b+c+d);equiv(orig2,L(S+Zc,T-P+Zc/2,Uc),{b:b+(V-P)*a,c:c+V*a,d:d-Zc*a/2})
orig3=[a*a,a*d,b*c+P*a*b+V*a*c,d*(b-c)+S*a*b+T*a*c,d*d+Uc*a*b+Zc*a*c];equiv(orig3,E(S+T,Uc,Zc),{b:b-V*a,c:c-P*a,d:d-S*a})
# s !=0 normalization for the sole Pfaffian family uses a relative scaling.
U=G(q,p0,s0,u0);V=G(q,al*de*p0,al*s0/de,al*u0/de**2);assert all(s.cancel(v.subs({a:al*a,d:de*d},simultaneous=True)-factor*w)==0 for v,w,factor in zip(U,V,[al*al,al,1,de,de*de]))
# The unlisted q=1,s=u=t=0 boundary is exactly the already verified G(q=1,p,0,0).
assert J(p0,0,0,0)==G(1,p0,0,0)
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite two-point support,N2=<bc,d(b-c),d²>,a² in U.','conclusion':'Every square-containing flag of N2 is excluded.','full_polynomial_kernel_count':22,'identically_deficient_kernel_count':20,'pfaffian_identity_count':5,'structural_obstruction':'The remaining four-dimensional kernel has every H divisible by z1 and a full source column equal to2i z1 d², giving an actual square relation.','coverage':'All four plane-stabilizer flag types; all six graph coefficients; all parameter values, including each zero coefficient and all denominator loci.','limitations':['Independent audit and novelty search remain pending.','Square-free flags of N2,all N3,plane-intersection dimension1,one-point support,c0,and other spectra remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all square-containing second-net flags excluded')
