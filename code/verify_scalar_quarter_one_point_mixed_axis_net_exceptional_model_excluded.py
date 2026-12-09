"""Exclude the N3 finite two-point square-free flag <ab,ac> with every graph coefficient and boundary."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_mixed_axis_net_exceptional_model_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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





models={'D1_sq_Kz':([a*a,a*(c+d),c*c,d*d,b*(c+d)+a*d],7,1,32-32*s.I)};pf_counts={};checked=[]
for rec in proof['families']:
 name=rec['name'];tail=name;U,n,kdet,mdet=models[tail];pars=[t];checked.append(tail);assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 pfrec=rec['pf'];vv=s.symbols('xi:'+str(n));Tr=s.Matrix(pfrec['variable_transform']);td=s.factor(Tr.det());assert td!=0 and not td.free_symbols;C=C0.subs(dict(zip(z,Tr*s.Matrix(vv))),simultaneous=True).applyfunc(s.expand);assert C==s.Matrix(pfrec['Cr']).applyfunc(s.expand);rr,*_=ring(pars+list(vv),s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert [list(ix)for ix in indices]==pfrec['pf_indices'];assert P==[rr.from_expr(s.sympify(v))for v in pfrec['pfaffians']]and H==[rr.from_expr(s.sympify(v))for v in pfrec['H']];pf_counts[name]=len(P);hs=[v.as_expr()for v in H];F=(Z*phaseinv*C).applyfunc(s.expand)




 targets=[rr.from_expr(s.sympify(e))for e in proof['membership']['targets']];actual=[rr.zero for _ in targets]
 for j,k,e in proof['membership']['witness']:actual[k]+=P[j]*rr.from_expr(s.sympify(e))
 assert actual==targets and len(targets)==5
 u0,u1,u2,u3,u4,u5,u6=vv
 expected=[u6**3*(u3-u4),u6**2*((u3-u4)*u5+2*u4*u6),u6**2*(u0*u6+u1*u5-u2*u4-u4*u4),2*u0*u1*u6*u6+2*u1*u1*u5*u6-2*u1*u2*u4*u6-2*u1*u4*u4*u6+u3**4-u4**4,3*u0*u1*u6*u6+3*u1*u1*u5*u6-3*u1*u2*u4*u6-3*u1*u4*u4*u6+2*u3**3*u4-2*u4**4]
 assert targets==[rr.from_expr(s.expand(e))for e in expected]
 assert s.expand(expected[3].subs(u6,0))==u3**4-u4**4 and s.expand(expected[4].subs(u6,0)-2*u4*(u3**3-u4**3))==0
 assert all(s.expand(h.subs({u6:0,u3:u4},simultaneous=True))==0 for h in hs)
 p,q,h,A,Cc,R,X=s.symbols('p q h A Cc R X');sub={u6:1,u3:0,u4:0,u1:p,u2:q,u5:h,u0:-p*h};Cb=C.subs(sub,simultaneous=True).applyfunc(s.expand);Hb=[s.expand(e.subs(sub,simultaneous=True))for e in hs]
 assert all(s.expand(e.subs({p:0,q:0}))==0 for e in Hb)
 assert s.Poly(Hb[3],p,q,h).monoms()==[(1,0,0)] and s.Poly(Hb[5],p,q,h).monoms()==[(0,1,0)]
 assert all(s.expand(e.as_expr().subs(sub,simultaneous=True))==0 for e in P)
 # Stabilizer action on the top, not merely on a parameter sample.
 B=Z*phaseinv;rows=list(B.T.rref()[1]);left=B[rows,:].inv();T=s.Matrix([[A,R,0,0],[0,A,0,0],[0,X,Cc,0],[0,-X,0,Cc]]);assert T.det()==A*A*Cc*Cc;QB=s.kronecker_product(T,T)*B;G=left*QB[rows,:];assert(B*G-QB).applyfunc(s.expand)==s.zeros(16,11)
 Ct=(G*Cb*G.T).applyfunc(s.expand);xi=[s.expand(Ct[j,k])for j,k in pfrec['real_coordinate_indices']];scale=A*Cc**3;pn=A*A*p/Cc**2;qn=A*(Cc*q+2*X*p)/Cc**2;hn=h+R/A;Cn=Cb.subs({p:pn,q:qn,h:hn},simultaneous=True)
 assert(Ct-scale*Cn).applyfunc(s.cancel)==s.zeros(11)
 # q,h are removed when p!=0; a square root sets p to one.
 assert s.cancel(qn.subs(X,-Cc*q/(2*p)))==0 and s.cancel(hn.subs(R,-A*h))==0
 # When p=0,q!=0 the diagonal ratio normalizes q, and the same h shear applies.
 assert s.cancel(qn.subs({p:0,A:Cc/q},simultaneous=True))==1
 from verify_x_full22 import exact_hilbert_from_coefficients
 def hilb(F,last):
  dom=s.QQ_I;cols=list(DomainMatrix.from_Matrix(F).convert_to(dom).rref()[1]);assert len(cols)==6;RR=F[:,cols];rels=[[(j//4,j%4,dom.from_sympy(RR[j,k]))for j in range(16)if RR[j,k]]for k in range(6)];return exact_hilbert_from_coefficients(rels,dom,last)[0]
 Fb=(B*Cb).applyfunc(s.expand)
 assert hilb(Fb.subs({p:0,q:1,h:0}),3)==[1,4,10,21]
 assert hilb(Fb.subs({p:1,q:0,h:0}),5)==[1,4,10,20,35,62]
 print('FIVE_IDENTITIES_TOP_ACTION_AND_TWO_HILBERT_OBSTRUCTIONS_PASS')
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,exact symmetric projection U=<a²,a(c+d),c²,d²,b(c+d)+ad>.','full_kernel_count':1,'pfaffian_count':142,'membership_identity_count':5,'quartic_membership_terms':31,'orbit_reduction':'Every rank-six,H!=0 candidate reduces to (p,q,h)=(0,1,0) or(1,0,0).','hilbert_obstructions':{'p_zero':[1,4,10,21],'p_nonzero':[1,4,10,20,35,62]},'conclusion':'All candidate tensors for this exact U are excluded.','limitations':['Other D1 square-flag boundary models and square-free flags remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: the exceptional mixed-axis one-point model is excluded')
