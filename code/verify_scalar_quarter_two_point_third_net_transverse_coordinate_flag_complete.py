"""Exclude the N3 finite two-point square-free flag <ac,ad> with every graph coefficient and boundary."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_third_net_transverse_coordinate_flag_complete';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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




from exact_gaussian_hilbert import GaussianField
from exact_multivariate_hilbert import hilbert
def Vc(tt,uu,vv,ww,xx,yy):return[a*c,a*d,b*c+tt*a*a+uu*a*b,c*d+vv*a*a+ww*a*b,d*d+xx*a*a+yy*a*b]
models=[('w1x1',Vc(t,0,0,1,1,y),[t,y],4,1,2*s.I),('w1_100',Vc(1,0,0,1,0,0),[t],5,1,2-2*s.I),('w1_101',Vc(1,0,0,1,0,1),[t],5,2,(1+s.I)/2),('v1',Vc(0,u,1,0,0,1),[u],7,4,-(1+s.I)/32),('v0t1_u0',Vc(1,0,0,0,0,1),[t],7,8,-(1+s.I)/32),('v0t1_u1',Vc(1,1,0,0,0,1),[t],7,16,-(1+s.I)/32)];assert len(proof['families'])==6;identity_count=0;pf_counts={};candidate_dims=None
for rec,(tail,U,pars,n,kdet,mdet)in zip(proof['families'],models):
 name='N3_sf_cd_'+tail;assert rec['name']==name and all(s.expand(s.sympify(v)-e)==0 for v,e in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 if tail in ['w1_100','w1_101']:assert HH==[0]*6;print('ALL_H_ZERO_PASS',name,flush=True);continue
 pfrec=rec['pf'];vv=s.symbols('xi:'+str(n));Tr=s.Matrix(pfrec['variable_transform']);td=s.factor(Tr.det());assert td!=0 and not td.free_symbols;C=C0.subs(dict(zip(z,Tr*s.Matrix(vv))),simultaneous=True).applyfunc(s.expand);assert C==s.Matrix(pfrec['Cr']).applyfunc(s.expand);rr,*_=ring(pars+list(vv),s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert [list(ix)for ix in indices]==pfrec['pf_indices'];assert P==[rr.from_expr(s.sympify(v))for v in pfrec['pfaffians']]and H==[rr.from_expr(s.sympify(v))for v in pfrec['H']];pf_counts[name]=len(P);hs=[v.as_expr()for v in H];F=(Z*phaseinv*C).applyfunc(s.expand)



 targets=[h*h for h in H]if tail!='v1'else[H[j]**e for j,e in enumerate([2,2,3,3,2])]+[(rr.from_expr(g)*H[5])**e for g,e in zip([vv[0],vv[1],vv[2],vv[3],vv[4]+vv[5],vv[6],u],[2,2,1,2,2,2,3])];actual=[rr.zero for _ in targets]
 for j,k,e in rec['witness']:assert 0<=j<len(P)and 0<=k<len(targets);actual[k]+=P[j]*rr.from_expr(s.sympify(e.replace('^','**')))
 assert actual==targets;identity_count+=len(targets)
 if tail=='v1':
  sub={u:0,vv[0]:0,vv[1]:0,vv[2]:0,vv[3]:0,vv[4]:-vv[5],vv[6]:0};hh=[s.expand(h.subs(sub,simultaneous=True))for h in hs];assert hh==[0,0,0,0,0,8*vv[5]**3];FF=F.subs(sub|{vv[4]:-1,vv[5]:1},simultaneous=True).applyfunc(s.expand);assert not FF.free_symbols;field=GaussianField([s.Symbol('dummy')]);rels=[[(k//4,k%4,field.from_sympy(v))for k,v in enumerate(FF[:,j])if v!=0]for j in range(11)];candidate_dims=hilbert(rels,field,4)[0];assert candidate_dims==[1,4,10,20,37]
 print('FULL_KERNEL_AND_PFAFFIAN_PASS',name,len(P),flush=True)
assert identity_count==30
# Exact arbitrary-graph shear and torus action.
L,X,al,be,ga=s.symbols('L X al be ga');base=Vc(t,u,v,w,x,y);moved=Vc(t+u*L-X*v-X*w*L,u-X*w,v+w*L,w,x+y*L,y)
def equiv(source,target,sub,rows):
 ZZ=s.Matrix.hstack(*map(tensor_quad,target));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(e.subs(sub,simultaneous=True)))for e in source]);TT=(ZZ[rows,:].inv()*ZT[rows,:]).applyfunc(s.cancel);assert(ZZ*TT-ZT).applyfunc(s.cancel)==s.zeros(16,5);det=s.factor(TT.det());assert det!=0;return det
assert equiv(base,moved,{b:b+X*d+L*a},[2,3,6,11,15])==1
scaled=Vc(al**2*t/(be*ga),al*u/ga,al**2*v/ga,al*be*w/ga,al**2*x,al*be*y);assert all(s.cancel(e.subs({a:al*a,b:be*b,c:ga*c},simultaneous=True)-fac*f)==0 for e,f,fac in zip(base,scaled,[al*ga,al,be*ga,ga,1]))
# Off the original plane, a=1 and the flag forces c=d=0.
assert [s.expand(e.subs({a:1,c:0,d:0},simultaneous=True))for e in base]==[0,0,t+u*b,v+w*b,x+y*b]
newpars=[t+u*L-X*v-X*w*L,u-X*w,v+w*L,w,x+y*L,y];assert all(s.cancel(e.subs({X:u/w,L:-v/w},simultaneous=True)-f)==0 for e,f in zip(newpars,[t-u*v/w,0,0,w,x-v*y/w,y]))
# w=1 then finite two-support means (t,x)!=(0,0). x!=0 scales to x=1.
def tor(tt,uu,vv,ww,xx,yy,av,bv,gv):
 av,bv,gv=map(s.sympify,[av,bv,gv]);return list(map(s.cancel,[av**2*tt/(bv*gv),av*uu/gv,av**2*vv/gv,av*bv*ww/gv,av**2*xx,av*bv*yy]))
assert tor(t,0,0,w,x,y,1,1/w,1)==[t*w,0,0,1,x,y/w]
assert tor(t,0,0,1,1/al**2,y,al,1/al,1)==[al**3*t,0,0,1,1,y]
assert tor(1/al**3,0,0,1,0,0,al,1/al,1)==[1,0,0,1,0,0]
assert tor(1/(al**3*y**2),0,0,1,0,y,al,1/(al*y),1/y)==[1,0,0,1,0,1]
# w=0,y!=0. Kill x; if v!=0 also kill t, and obtain the entire one-parameter model.
assert [s.cancel(e.subs({w:0,L:-x/y,X:(t-u*x/y)/v},simultaneous=True))for e in newpars]==[0,u,v,0,0,y]
assert tor(0,u,v,0,0,y,1,1/y,v)==[0,u/v,1,0,0,1]
# If v=0, finite two-support forces t!=0 after killing x. Normalize u to0or1.
assert tor(t,0,0,0,0,y,1,1/y,t*y)==[1,0,0,0,0,1]
assert tor(t,al**2*y*t,0,0,0,y,al,1/(al*y),al**3*y*t)==[1,1,0,0,0,1]
# Roots used above exist in the algebraically closed characteristic-zero field.
# w=y=0,x=0: after swapping a,d and replacing c, the new plane restriction
# has rank3 when v!=0 and rank2 when v=0; the former is the ad square flag.
sub={a:d,d:a,c:c-u*d};m=[s.expand(e.subs(sub,simultaneous=True))for e in Vc(t,u,v,0,0,0)];expected=[c*d-u*d*d,a*d,b*c+t*d*d,a*c-u*a*d+v*d*d,a*a];assert m==list(map(s.expand,expected));Q=s.Matrix([[s.Poly(e.subs(a,0),b,c,d).coeff_monomial(mon)for e in m]for mon in[b*c,c*d,d*d]]);assert s.expand(Q[:,[0,2,3]].det())==-v;assert Q[:2,[0,2]].det()==-1
# w=y=0,x!=0 scales to x=1. Exact two-square decomposition.
la,mu,pp=s.symbols('la mu pp');normal=[a*a,d*d,a*c,d*c,b*c+la*a*b+mu*b*d+pp*a*d];sub={a:(a+d)/2,d:(a-d)/2,c:c+v*(a-d)/2};assert equiv(Vc(t,u,v,0,1,0),[e.subs({la:(u+v)/2,mu:(u-v)/2,pp:t/2},simultaneous=True)for e in normal],sub,[0,15,2,11,6])!=0
# Replacing c by c-mu*d yields N3 with the c-mu*d square flag.
newnormal=[a*a,d*d,a*(c-mu*d),d*c,b*c+la*a*b+pp*a*d];assert equiv(normal,newnormal,{c:c-mu*d},[0,15,2,11,6])!=0
# mu!=0 is the completed mixed c+d flag. mu=0 is the completed ac flag.
assert equiv([e.subs(mu,0)for e in newnormal],[a*a,a*c,b*c+pp*a*d,c*d-la*a*d,d*d],{c:c-la*a},[0,2,6,11,15])!=0
assert s.solve([(u+v)/2,(u-v)/2,t/2],[t,u,v])=={t:0,u:0,v:0}
# Thus all finite-two-support graphs survive only at t=u=v=w=y=0,x!=0.
# The explicit x=1 change above is exactly the already classified Ore projection.
dependencies=['scalar_quarter_two_point_plane_pencil_excluded','scalar_quarter_two_point_third_net_ad_square_flag_excluded','scalar_quarter_two_point_third_net_mixed_cd_square_flag_excluded','scalar_quarter_two_point_third_net_ac_square_flag_complete','scalar_quarter_two_point_third_net_ore_model_complete']
for dep in dependencies:
 path=ROOT/'certificates'/f'{dep}_certificate.json';assert path.exists() and json.loads(path.read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite base with exactly two support points,N3 plane restriction,U intersect aV=<ac,ad>.','conclusion':'In the complete graph V(t,u,v,w,x,y),AS regularity is possible only at t=u=v=w=y=0,x!=0;these projections give exactly the already classified Ore families O2,O1,O0 and their conjugates.','full_polynomial_kernel_count':6,'polynomial_identity_count':identity_count,'pfaffian_counts':pf_counts,'exceptional_candidate_hilbert':candidate_dims,'coverage':'Six universal full kernels;all30identities;one isolated A4=37 obstruction;all parameter normalizations;remaining boundaries reduced by explicit plane changes to the complete square-flag classification.','limitations':['The finite base with exactly two support points is essential;omitted parameter cases have another point or a line.','Independent audit and novelty search remain pending.','The other four square-free flags,plane restriction dimension four,and other global strata remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: transverse coordinate flag completely classified')
