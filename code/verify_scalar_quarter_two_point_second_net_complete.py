"""Complete N2:23 full kernels,20 Pfaffian identities,and a two-cycle obstruction."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_second_net_complete';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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
models=[
 ('N2_last_y1v1',G(q,t,1,0,x,1),[q,t,x],1,1,-256*q*q*(q-1)),
 ('N2_last_y1v0',G(q,t,0,0,x,1),[q,t,x],3,1,(-8-8*s.I)*(q-1)**2*(q*x*x+t)**3),
 ('N2_last_y0w1',G(q,t,v,1,x,0),[q,t,v,x],2,(2*(q-1))**2,-128*q**3*x**4*(q-1)),
 ('N2_last_yw0x1',G(q,t,0,0,1,0),[q,t],3,1,(-8-8*s.I)*q**3*(q-1)**2),
 ('N2_last_ywx0v1',G(q,0,1,0,0,0),[q],5,(3*(q-1))**5,(6+6*s.I)*q**5*(q-1)),
 ('N2_last_y1v1_q1',G(1,t,1,0,x,1),[t,x],2,1,32-32*s.I),
 ('N2_last_y1v0_q1',G(1,t,0,0,x,1),[t,x],5,32,(-1+s.I)*(t+x*x)**3/2),
 ('N2_last_y0w1_q1',G(1,t,v,1,x,0),[t,v,x],2,1,-64*s.I*x**4),
 ('N2_last_yw0x1_q1',G(1,t,0,0,1,0),[t],5,1,-1+s.I),
 ('N2_last_ywx0v1_q1',G(1,0,1,0,0,0),[t],5,1,-2+2*s.I),
 ('N2_last_y0w1_x0',G(q,t,v,1,0,0),[q,t,v],5,1,(-2+2*s.I)*q*q*(q*v*v+t)**3),
 ('N2_q0_y1v1',G0(t,u,1,0,0,1),[t,u],3,1,-8-8*s.I),
 ('N2_q0_y1v0t1',G0(1,u,0,0,0,1),[u],3,1,-8-8*s.I),
 ('N2_q0_y0w1t1',G0(1,0,0,1,x,0),[x],4,(2*x*(x-1))**4,4*s.I*x*x*(x-1)),
 ('N2_q0_y0w1t1x0',G0(1,0,0,1,0,0),[u],5,1,2-2*s.I),
 ('N2_q0_y0w1t1x1',G0(1,0,0,1,1,0),[u],4,16,-8),
 ('N2_q0_y0w1t0',G0(0,0,0,1,x,0),[x],4,1,-4*x**3),
 ('N2_q0_yw0u1x1',G0(0,1,0,0,1,0),[u],4,1,-2*s.I),
 ('N2_q0_yw0u1x0v1',G0(0,1,1,0,0,0),[u],5,243,6+6*s.I),
 ('N2_q0_slopes0x1t0',G0(0,0,0,0,1,0),[u],5,1,s.I/2),
 ('N2_q0_slopes0x1t1',G0(1,0,0,0,1,0),[u],5,32,s.I),
 ('N2_q0_slopes0x0v1',G0(0,0,1,0,0,0),[u],7,2187,(-3+3*s.I)/8),
 ('N2_q0_slopes0xv0t1',G0(1,0,0,0,0,0),[u],7,1,(-1-s.I)/2)];assert len(proof['families'])==23
pf_specs={'N2_q0_y0w1t1':(103,[1,2,3,4,5]),'N2_q0_y0w1t1x1':(68,[1,2,3,4,5]),'N2_q0_y0w1t0':(87,[4]),'N2_q0_yw0u1x1':(75,[2,4,5]),'N2_q0_slopes0x0v1':(117,list(range(6)))};zero_count=0;identity_count=0
for rec,(name,U,pars,n,kdet,mdet)in zip(proof['families'],models):
 assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C=(phase*T*phase).applyfunc(s.expand);assert C==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[s.expand(sum(rad[j]*C[j,5+k]for j in range(5)))for k in range(6)]
 if name not in pf_specs:assert H==[0]*6;zero_count+=1
 else:
  pfrec=rec['pf'];vv=s.symbols('u:'+str(n));Tr=s.Matrix(pfrec['variable_transform']).applyfunc(s.sympify);td=s.factor(Tr.det());assert td!=0 and not td.free_symbols;Cr=C.subs(dict(zip(z,Tr*s.Matrix(vv))),simultaneous=True).applyfunc(s.expand);assert Cr==s.Matrix(pfrec['Cr']).applyfunc(s.expand);polyvars=([x]if x in Cr.free_symbols else[])+list(vv);rr,*_=ring(polyvars,s.QQ);CC=[[rr.from_expr(e)for e in row]for row in Cr.tolist()]
  @lru_cache(None)
  def pf(ix):
   if not ix:return rr.one
   return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
  indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[pf(ix).primitive()[1]for ix in indices];radp=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[sum((radp[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];count,targets=pf_specs[name];assert len(P)==count and rec['target_indices']==targets;assert [list(ix)for ix in indices]==pfrec['pf_indices'];assert P==[rr.from_expr(s.sympify(e))for e in pfrec['pfaffians']] and HH==[rr.from_expr(s.sympify(e))for e in pfrec['H']];actual=[rr.zero for _ in targets]
  for j,k,expr in rec['witness']:assert 0<=j<len(P)and 0<=k<len(targets);actual[k]+=P[j]*rr.from_expr(s.sympify(expr.replace('^','**')))
  assert actual==[HH[j]**2 for j in targets];identity_count+=len(targets)
  if name=='N2_q0_y0w1t0':
   hs=[e.as_expr()for e in HH];assert all(e.subs(vv[0],0)==0 for e in hs);assert hs[4]==vv[0]*vv[3]**2;sub={vv[3]:0};assert all(s.expand(e.subs(sub)-expected)==0 for e,expected in zip(hs,[0,-vv[0]*vv[2]*(vv[0]*x-vv[0]+2*vv[1]),0,0,0,0]))
   F=(Z*phaseinv*Cr).subs(sub).applyfunc(s.expand);ac=s.zeros(16,1);ca=s.zeros(16,1);ac[2]=1;ca[8]=1;assert(F[:,2]+2*vv[2]*((1+s.I)*ac+(1-s.I)*ca)).applyfunc(s.expand)==s.zeros(16,1);assert(F[:,8]-vv[2]*((-1+s.I)*ac+(-1-s.I)*ca)).applyfunc(s.expand)==s.zeros(16,1);assert s.expand(F[[2,8],[2,8]].det()-8*s.I*vv[2]**2)==0;print('FULL_SOURCE_AC_CA_TWO_CYCLE_PASS',flush=True)
  else:assert all(HH[j]==0 for j in range(6)if j not in targets)
  print('PFAFFIAN_IDENTITIES_PASS',name,count,len(targets),flush=True)
 print('FULL_KERNEL_AND_OBSTRUCTION_PASS',name,n,flush=True)
assert zero_count==18 and identity_count==20
# Exact complete graph actions; the fixed row minor is constant for every q, including0.
XX,zz,al,de=s.symbols('XX zz al de');base=V(q,t,u,v,w,x,y);rows=[2,3,6,7,15]
def equiv(U,V,subs):
 ZS=s.Matrix.hstack(*map(tensor_quad,V));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(e.subs(subs,simultaneous=True)))for e in U]);T=(ZS[rows,:].inv()*ZT[rows,:]).applyfunc(s.cancel);assert(ZS*T-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(T.det())==1
shifted=V(q,t+XX*v-XX*XX*x,u+XX*w-XX*XX*y,v-2*XX*x,w-2*XX*y,x,y);equiv(base,shifted,{b:b+XX*d,c:c-XX*d})
shifted=V(q,t+u*zz+q*zz*zz,u+2*q*zz,v+w*zz,w,x+y*zz,y);equiv(base,shifted,{b:b+zz*a,c:c+q*zz*a})
scaled=V(q,al*al*t,al*u,al*al*v/de,al*w/de,al*al*x/de**2,al*y/de**2);assert all(s.cancel(e.subs({a:al*a,d:de*d},simultaneous=True)-factor*f)==0 for e,f,factor in zip(base,scaled,[al,al*de,1,de,de*de]))
# Five q!=0 normal forms are exhaustive under these actions. These identities check the decisive eliminations.
assert s.expand((w-2*XX*y).subs(XX,w/(2*y)))==0
assert s.expand((u+2*q*zz).subs(zz,-u/(2*q)))==0
assert s.expand((u+XX*w).subs(XX,-u/w))==0
assert s.expand((v-2*XX*x).subs(XX,v/(2*x)))==0
assert s.expand((t+XX*v).subs(XX,-t/v))==0
assert s.cancel((al*y/de**2).subs(al,de**2/y)-1)==0
assert s.cancel((al*al*v/de).subs(al,de**2/y)-de**3*v/y**2)==0
# Affine base-point conditions. In q0 they are exactly three affine linear equations.
ss=s.symbols('ss');assert [s.expand(e.subs({a:1,b:ss,c:q*ss,d:0},simultaneous=True))for e in base[2:]]==[q*ss*ss+t+u*ss,v+w*ss,x+y*ss];assert s.expand((q*ss*ss+t).subs(ss,-x)-(t+q*x*x))==0;assert s.expand((q*ss*ss+t).subs(ss,-v)-(t+q*v*v))==0
# The stabilizer action on the annihilator direction yields exactly the three square-free flag types.
BB,DD,pb,pc,pd=s.symbols('BB DD pb pc pd');mat=s.Matrix([[BB,0,0],[0,BB,0],[XX,-XX,DD]]);pvec=s.Matrix([pb,pc,pd]);new=s.Matrix([(pb-XX*pd/DD)/BB,(pc+XX*pd/DD)/BB,pd/DD]);assert(mat.T*new-pvec).applyfunc(s.cancel)==s.zeros(3,1);assert new.subs({BB:(pb+pc)/2,DD:pd,XX:(pb-pc)/2},simultaneous=True).applyfunc(s.cancel)==s.Matrix([1,1,1]);assert new.subs({pc:-pb,DD:pd,XX:pb},simultaneous=True).applyfunc(s.cancel)==s.Matrix([0,0,1]);assert new.subs({pd:0,BB:pb},simultaneous=True).applyfunc(s.cancel)==s.Matrix([1,pc/pb,0])
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite exactly two-point support,N2=<bc,d(b-c),d²>.','conclusion':'Every N2 flag is excluded: this verifier closes the parameterized square-free flag;323–325 cover the other flags.','full_polynomial_kernel_count':23,'identically_deficient_kernel_count':18,'pfaffian_identity_count':20,'structural_obstruction':'One remaining locus has actual relations ac and ca, giving a forbidden five-letter relation path without a domain assumption.','coverage':'All directions including q=0,1; all six original graph coefficients; all zero/nonzero normalization branches and rank-jump boundaries.','limitations':['Independent audit and novelty search remain pending.','N3,plane-intersection dimension1,one-point support,c0,and other spectra remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: second two-point plane net completely excluded')
