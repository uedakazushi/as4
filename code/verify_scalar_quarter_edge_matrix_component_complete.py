"""Complete a specified edge component; not the full edge-support locus."""
import json,sys,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
src=json.load(open('certificates/scalar_quarter_four_point_projection_kernels_certificate.json'));rec=next(r for r in src['all10_support_charts']if r['case']=='edge');t=s.symbols('t:12');u=s.symbols('u:12');D=s.diag(*([1]*5+[-s.I]*6));C0=D*s.Matrix(rec['B'])*D;units=[]
for v in t:
 co=[q for q in C0.diff(v)if q];unit=s.I if any(s.im(q)!=0 for q in co)else s.S.One;assert all(s.im(q/unit)==0 for q in co);units.append(unit)
C0=C0.subs({v:v/uu for v,uu in zip(t,units)},simultaneous=True).applyfunc(s.expand)
from itertools import combinations
selected=list(combinations(range(5),2))+[(0,9),(1,8)];Q=s.Matrix([C0[j,k]for j,k in selected]).jacobian(t);print('coorddet',Q.det(),flush=True);C=C0.subs(dict(zip(t,Q.inv()*s.Matrix(u))),simultaneous=True).applyfunc(s.expand);B=(D.inv()*C*D.inv()).applyfunc(s.expand)
a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c,a*d,b*c,b*d,c*d]),*K)
x,y,z,w=s.symbols('x y z w');M=s.Matrix([[x,y],[z,w]]);delta=M.det();S=-(x+w)/4;Delta=-s.I*(x-w)/2;DD=(delta+1)/2;EE=(delta-1)/(2*s.I);diff=(Delta-DD+EE)/2;r=(S-diff)/2;v=(S+diff)/2;ss=2*v+DD;tt=2*r+EE;aa=s.I*y/2;bb=-s.I*z/2;vals=[aa,0,ss,0,tt,0,0,bb,0,0,r,v];sub=dict(zip(u,vals));BM=B.subs(sub,simultaneous=True).applyfunc(s.expand)
F=2*u[0]*u[7]+u[2]*u[4]-2*u[4]*u[10]-2*u[2]*u[11]-4*u[10]*u[11];assert s.expand(F.subs(sub,simultaneous=True))==0
P=u[2]-2*u[11]+s.I*(u[4]-2*u[10]);QQ=s.conjugate(P).subs({s.conjugate(vv):vv for vv in u});assert s.expand(P.subs(sub,simultaneous=True)-delta)==0;assert s.expand(QQ.subs(sub,simultaneous=True)-1)==0
# Columns express cw=M(w)c, wd=-i M(dw), dc=i det(M)cd.
R=s.zeros(16,6);R[1,0]=1;R[4,0]=-1
for j in range(2):
 R[8+j,1+j]=1;R[4*j+3,3+j]=1
 for k in range(2):R[4*k+2,1+j]=-M[k,j];R[12+k,3+j]=s.I*M[k,j]
R[14,5]=1;R[11,5]=-s.I*delta
piv=[1,8,9,3,7,14];assert R[piv,:]==s.eye(6)
Fmat=Z*BM;assert(Fmat-R*Fmat[piv,:]).applyfunc(s.expand)==s.zeros(16,11)
assert cyclic(s.Matrix(list(Z*BM*Z.T)),s.I).applyfunc(s.expand)==s.zeros(256,1)
print('UNIVERSAL_SOURCE_RELATIONS_PASS',flush=True)
from functools import lru_cache
@lru_cache(None)
def pf(ix):
 if not ix:return s.S.One
 return s.expand(sum((-1)**j*C[ix[0],ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))))
rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H0=s.factor(sum(rad[j]*C[j,5]for j in range(5)));h=s.factor(H0.subs(sub,simultaneous=True));print('H0',H0,'matrixH0',h,flush=True)
print('A',s.factor((u[4]+2*u[11]).subs(sub,simultaneous=True)),'B',s.factor((u[2]+2*u[10]).subs(sub,simultaneous=True)),'L',s.factor((u[2]+u[4]-2*u[10]-2*u[11]).subs(sub,simultaneous=True)),flush=True)
# Recover every point of the stated component on Q!=0, with no u0 chart.
branch={u[j]:0 for j in [1,3,5,6,8,9]};variables=[u[j]for j in [0,2,4,7,10,11]]
def modF(q):
 num=s.fraction(s.cancel(q))[0];return s.Poly(num,*variables,extension=s.I).rem(s.Poly(F,*variables,extension=s.I)).as_expr()
A=u[4]+2*u[11];BB=u[2]+2*u[10];LL=u[2]+u[4]-2*u[10]-2*u[11]
assert modF(H0.subs(branch)+A*BB*LL/4)==0
mu=s.Matrix([[-2*(u[10]+u[11])+s.I*(u[2]-u[4]),-2*s.I*u[0]],[2*s.I*u[7],-2*(u[10]+u[11])-s.I*(u[2]-u[4])]])/QQ
assert modF(mu.det()-P/QQ)==0
mu_sub=dict(zip([x,y,z,w],list(mu)))
for j in range(12):assert modF(QQ*vals[j].subs(mu_sub,simultaneous=True)-u[j].subs(branch))==0 if hasattr(vals[j],'subs')else u[j].subs(branch)==0
assert s.expand(LL-((1-s.I)*P+(1+s.I)*QQ)/2)==0
# Swapping c,d keeps this component and interchanges P,Q up to nonzero units.
perm=[0,1,3,2];PS=s.zeros(5);PS[1,0]=PS[0,1]=PS[3,2]=PS[2,3]=PS[4,4]=1;PK=s.zeros(6);edges=list(combinations(range(4),2))
for j,(aa0,bb0)in enumerate(edges):
 pair=(perm[aa0],perm[bb0]);PK[edges.index(tuple(sorted(pair))),j]=1 if pair[0]<pair[1]else -1
T=s.diag(PS,PK);Cp=(T*C*T.T).applyfunc(s.expand);sw={uu:Cp[j,k]for uu,(j,k)in zip(u,selected)}
assert(C.subs(sw,simultaneous=True)-Cp).applyfunc(s.expand)==s.zeros(11)
assert all(s.expand(sw[u[j]].subs(branch))==0 for j in [1,3,5,6,8,9])
assert modF(F.subs(sw,simultaneous=True).subs(branch))==0
ps=s.expand(P.subs(sw,simultaneous=True));qs=s.expand(QQ.subs(sw,simultaneous=True));assert s.expand(ps-s.I*QQ)==0 and s.expand(qs+s.I*P)==0
print('COMPONENT_COVERAGE_AND_ALL_BOUNDARIES_PASS',flush=True)
# The source H0 is nonzero exactly on these three factors; det(M) may be zero.
factors=[s.det(s.eye(2)-M),s.det(M-s.I*s.eye(2)),delta+s.I]
assert s.expand(h-s.I*(1-s.I)*s.prod(factors)/32)==0
assert s.expand((BM+BM.T)[0,0])==0
# At det(M)=0, choose any nonzero v in ker(M). Then cv=vd=dc=0,
# so d,c,v,d,c violates the no-relation-path lemma. All three relations
# are actual columns/linear combinations of R, whose pivot minor is 1.
v0,v1=s.symbols('v0 v1');vv=s.Matrix([v0,v1]);cv=s.zeros(16,1);vd=s.zeros(16,1)
for j in range(2):cv[8+j]=vv[j];vd[4*j+3]=vv[j]
assert(cv-R[:,1:3]*vv)[[2,6],:]==M*vv
assert(vd-R[:,3:5]*vv)[[12,13],:]==-s.I*M*vv
assert R[14,5]==1 and R[11,5]==-s.I*delta
# The regular locus is an iterated Ore extension; the two matrices commute.
N=s.I*M.inv();assert(M*N-s.I*s.eye(2)).applyfunc(s.cancel)==s.zeros(2)
assert(N*M-M*N).applyfunc(s.cancel)==s.zeros(2)
print('REGULAR_ORE_LOCUS_AND_SINGULAR_RELATION_PATH_PASS',flush=True)
def can(mm):
 out=s.zeros(16,6);out[1,0]=1;out[4,0]=-1
 for j in range(2):
  out[8+j,1+j]=1;out[4*j+3,3+j]=1
  for k in range(2):out[4*k+2,1+j]=-mm[k,j];out[12+k,3+j]=s.I*mm[k,j]
 out[14,5]=1;out[11,5]=-s.I*mm.det();return out
p0,p1,p2,p3=s.symbols('p0:4');PP=s.Matrix([[p0,p1],[p2,p3]]);GG=s.diag(PP,s.eye(2));target=(PP*M*PP.inv()).applyfunc(s.cancel);RR=can(target);FF=s.kronecker_product(GG,GG)*R
assert(FF-RR*FF[piv,:]).applyfunc(s.cancel)==s.zeros(16,6)
swap=s.eye(4);swap[2,2]=swap[3,3]=0;swap[2,3]=swap[3,2]=1;FF=s.kronecker_product(swap,swap)*R;RR=can(N);assert(FF-RR*FF[piv,:]).applyfunc(s.cancel)==s.zeros(16,6)
assert s.cancel(s.I*N.det()-1/(s.I*delta))==0
rr0,rr1=s.symbols('r s');J=s.Matrix([[rr0,1],[0,rr0]]);flip=s.diag(1,-1);assert flip*J*flip==s.Matrix([[rr0,-1],[0,rr0]])
assert(s.I*J.inv()-flip*J*flip).applyfunc(lambda q:s.rem(s.fraction(s.cancel(q))[0],rr0**2-s.I,rr0))==s.zeros(2)
assert s.Matrix([list(PP*s.diag(rr0,rr1)-s.diag(rr0,rr1)*PP)]).jacobian([p0,p1,p2,p3]).rank()==2
assert s.Matrix([list(PP*J-J*PP)]).jacobian([p0,p1,p2,p3]).rank()==2
print('COMPLETE_CONJUGACY_INVERSION_ACTION_AND_AUT_GROUPS_PASS',flush=True)
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_edge_matrix_component_complete'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Complete regularity and ordinary isomorphism classification of the explicitly stated edge component u1=u3=u5=u6=u8=u9=0,F=0,H0!=0; not complete edge support.','selected_coordinates':selected,'coordinate_determinant':str(Q.det()),'C':C.tolist(),'component_constraint':str(F),'component_zero_coordinates':[1,3,5,6,8,9],'P':str(P),'Q':str(QQ),'H0':str(H0),'normalized_coefficient_map':list(map(str,vals)),'matrix_from_coefficients':mu.tolist(),'relation_basis':R.tolist(),'pivot_rows':piv,'matrix_H0':str(h),'regular_open':'det M, det(I-M), det(M-i I), det M+i all nonzero','singular_exclusion':'det M=0: any nonzero v in ker M gives dc=cv=vd=0 and forbidden path d,c,v,d,c.','isomorphism':'Mprime conjugate to M or i*M^(-1)','normal_forms':['unordered eigenvalues r,s in k*, neither 1 nor i, rs!=-i; quotient (r,s)~(i/r,i/s)','Jordan r I+J, r!=0,1,i and r^2!=-i; quotient r~i/r'],'graded_automorphisms':{'distinct_eigenvalues':'Gm^4; when rs=i, Gm^4 semidirect C2 swapping both pairs','scalar':'GL2 x Gm^2; when r^2=i, GL2 x (Gm^2 semidirect C2)','Jordan':'Gm^3 x Ga; when r^2=i, semidirect C2 negating Ga and swapping c,d scalings'},'limitations':['Other edge components and their possible overlaps with this family remain open; no complete edge-support claim.','Generic six-edge coefficients, other base configurations, c0 and global strata remain open.','Independent audit and novelty search remain pending.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=str)+'\n');print('PASS: complete stated edge matrix component, singular boundary exclusion and all isomorphisms')
