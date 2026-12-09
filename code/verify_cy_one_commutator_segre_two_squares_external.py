"""External-commutator chart of U=<ac,ad,bc,bd,a²+c²>."""
from pathlib import Path
from functools import lru_cache
from itertools import combinations
import json
import sympy as s
from verify_cy_one_commutator_rankfour_projections import CASES as PROJECTIONS
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K,cyclic
from verify_cy_two_commutators_disjoint_segre import PBW_check

x=s.symbols('x:15');g=s.symbols('g');h,delta,theta=s.symbols('h delta theta');a,b,c,d=Y
U=s.Matrix.hstack(*map(tensor_quad,PROJECTIONS['S4_11']));Km=s.Matrix.hstack(*K);E=U.row_join(Km)
A=s.zeros(4);A[0,3]=A[3,0]=s.Rational(1,2);A[1,2]=A[2,1]=-s.Rational(1,2);AA=s.diag(A,0)
J=s.zeros(6)
for i,j,v in [(0,5,1),(1,4,-1),(2,3,1)]:J[i,j]=J[j,i]=v
C=s.zeros(6);C[1,4]=C[4,1]=s.Rational(1,8);C[2,3]=C[3,2]=-s.Rational(1,8)
B=s.Matrix([[-2*x[12],x[0],x[1]+2*x[14],x[3]-2*x[9],x[5],2*x[11]],[-2*x[13],x[1],x[2],x[5],x[6],0],
 [0,x[3],x[5],x[4],x[7],2*x[13]],[0,x[5],x[6],x[7],x[8],0],list(x[9:15])])
F=E*(AA.row_join(B).col_join(B.T.row_join(C+g*J)))*E.T
D=(C+g*J-B[:4,:].T*A.inv()*B[:4,:]).applyfunc(s.expand)
R=s.Matrix.hstack(U[:,:4]+Km*B[:4,:].T*A.inv(),K[5],U[:,4]+g*K[0])
CASES={'A_h':{x[1]:h-1},'A_delta':{x[0]:1,x[1]:-1,x[2]:delta},'A_zero':{x[1]:-1},
 'A_c':{x[0]:1,x[1]:-1},'A_d':{x[1]:-1,x[2]:1},'B_c1':{x[3]:1},'B_c2':{x[4]:1},
 'B_dtheta':{x[1]:-2,x[2]:theta,x[8]:1},'B_d1':{x[1]:-2,x[6]:1}}

def normal(name):
 out={v:s.Integer(0) for v in x};out.update({x[14]:1,g:s.Rational(1,8)});out.update(CASES[name]);return out

def weighted_PBW(RR,order):
 """Degree, then number of non-d letters, then lexicographic order; d is index 3."""
 pos={v:i for i,v in enumerate(order)};rules={};rows=[4*i+j for j,i in combinations(order,2)]
 for n,(j,i) in enumerate(combinations(order,2)):
  rel=(RR*RR[rows,:].inv()[:,n]).applyfunc(s.cancel);assert rel[4*i+j]==1
  rhs={divmod(l,4):-v for l,v in enumerate(rel) if v and l!=4*i+j}
  assert all((sum(a!=3 for a in w),tuple(pos[a] for a in w))<(int(i!=3)+int(j!=3),(pos[i],pos[j])) for w in rhs)
  rules[(i,j)]=rhs
 @lru_cache(None)
 def reduce(w):
  for i in range(len(w)-1):
   if w[i:i+2] in rules:return first(w,i)
  return {w:s.Integer(1)}
 def first(w,i):
  out={}
  for mid,c0 in rules[w[i:i+2]].items():
   for v,c1 in reduce(w[:i]+mid+w[i+2:]).items():out[v]=s.expand(out.get(v,0)+c0*c1)
  return {w:s.cancel(v) for w,v in out.items() if s.cancel(v)!=0}
 overlaps=[]
 for k,j,i in combinations(order,3):
  ww=(i,j,k);assert first(ww,0)==first(ww,1);overlaps.append(str(ww))
 return {'order':order,'monomial_order':'total degree, number of non-d letters, then lexicographic order','rules':{str(w):{str(v):str(c) for v,c in rhs.items()} for w,rhs in rules.items()},'resolved_ambiguities':overlaps}

def main():
 root=Path(__file__).resolve().parents[1]
 assert cyclic(s.Matrix(list(F)),1)==s.zeros(256,1)
 external={x[i]:0 for i in range(10,14)};ss,tt=s.symbols('ss tt');external.update({x[9]:ss,x[14]:tt})
 H=B[:4,1:5].subs(external);KJ=(H-H.T)*(2*A)
 assert KJ**3==s.zeros(4) and s.trace(H*(2*A))==0
 assert KJ[0,1]!=0 or KJ[0,2]!=0
 DD=D.subs(external);e=s.Matrix([tt,0,0,0,0,-ss]);assert s.expand((e.T*DD*e)[0]+2*g*ss*tt)==0
 assert DD[[0,5],[0,5]]==s.Matrix([[0,g],[g,0]])
 # Once one external component survives, normalize b=cd; the full isotropic reduction is exact.
 base={x[i]:0 for i in range(9,14)};base[x[14]]=1
 H=B[:4,1:5].subs(base);G=s.groebner(list(D[1:5,1:5].subs(base)),g,*x[:9],order='grevlex')
 assert G.reduce(g-s.Rational(1,8))[1]==0
 # All actual normalized group actions preserve the two added squares.
 r,t,u,v,w=s.symbols('r t u v w',nonzero=True)
 P=r*s.Matrix([[1,u],[0,1]])
 def aut(name,PP,QQ):
  FF=F.subs(normal(name));T=s.kronecker_product(s.diag(PP,QQ),s.diag(PP,QQ))
  assert (T*FF*T.T-PP.det()*QQ.det()*FF).applyfunc(s.cancel)==s.zeros(16),name
 results=[]
 for name in CASES:
  FF=F.subs(normal(name));RR=R.subs(normal(name));order=[3,2,0,1] if name.startswith('B_d') else [2,0,1,3]
  pbw=weighted_PBW(RR,order) if name.startswith('B_d') else PBW_check(RR,order)
  lead=[4*i+j for j,i in combinations(order,2)];RN=(RR*RR[lead,:].inv()).applyfunc(s.cancel)
  assert (FF-RN*FF[lead,:]).applyfunc(s.cancel)==s.zeros(16)
  W=s.Matrix(4,64,list(FF));assert s.expand(W[:,[2,3,11,27]].det())==s.Rational(1,64)
  results.append({'name':name,'nonzero_coordinates':{str(z):str(vv) for z,vv in CASES[name].items()},'PBW':pbw,'first_flattening_minor':'1/64'})
  for ep in [1,-1]:
   if name=='A_h':QQ=s.diag(ep*r,w);PP=P
   elif name in ['A_delta','A_d']:QQ=ep*r*s.eye(2);PP=P
   elif name=='A_zero':QQ=s.Matrix([[ep*r,v],[0,w]]);PP=P
   elif name=='A_c':QQ=s.Matrix([[ep*r,v],[0,ep*r]]);PP=P
   elif name=='B_c1':QQ=ep*r*s.Matrix([[1,-u],[0,1]]);PP=P
   else:QQ=ep*r*s.eye(2);PP=r*s.eye(2)
   aut(name,PP,QQ)
 # Orbit coordinate transformations, with q=ep*r and w arbitrary.
 q=s.symbols('q',nonzero=True);QQ=s.Matrix([[q,v],[0,w]]);GG=s.kronecker_product(P,QQ)
 Hb=H.subs({x[i]:0 for i in [1,2,5,6,7,8]});Hbp=(GG*Hb*GG.T/(r*r*q*w)).applyfunc(s.cancel)
 assert s.cancel(Hbp[0,0]-q*(x[0]+2*u*x[3]+u*u*x[4])/w-2*v/w)==0
 assert s.cancel(Hbp[0,2]-q*(x[3]+u*x[4])/w)==0
 assert s.cancel(Hbp[2,2]-q*x[4]/w)==0
 Hd=H.subs({**{x[i]:0 for i in [0,3,4,5,7]},x[1]:-2});GG=s.kronecker_product(P,s.diag(q,w))
 Hdp=(GG*Hd*GG.T/(r*r*q*w)).applyfunc(s.cancel)
 assert s.cancel(Hdp[1,1]-w*(x[2]+2*u*x[6]+u*u*x[8])/q)==0
 assert s.cancel(Hdp[1,3]-w*(x[6]+u*x[8])/q)==0 and s.cancel(Hdp[3,3]-w*x[8]/q)==0
 # For the aL2 image, a Borel congruence gives the two marked semisimple types and three degenerations.
 S=s.Matrix([[x[0],x[1]+1],[x[1]+1,x[2]]]);Sp=QQ*S*QQ.T/(q*w)
 assert s.cancel(Sp.det()-S.det())==0
 report={'status':'PASS','scope':'U=<ac,ad,bc,bd,a²+c²>, actual commutator in Lambda²(L1)+Lambda²(L2).',
 'external_reduction':'gamma*s*t=0; gamma=0 is impossible by the trace-zero conformal-orthogonal nilpotent-skew lemma. Block exchange and scaling give b=cd, gamma=1/8.',
 'nilpotent_skew_certificate':{'cube_zero':True,'square':str(KJ**2)},'normal_forms':results,
 'parameter_domains':{'A_h':'h!=0, exact equality only','A_delta':'delta!=0, exact equality only','B_dtheta':'theta arbitrary, exact equality only'},
 'isolated_types':['A_zero','A_c','A_d','B_c1','B_c2','B_d1'],
 'automorphism_summary':'All groups are the explicit block matrices in the theorem, including both epsilon components; all verified on the full top.',
 'uniform_regularity':'All four overlaps and the constant first-flattening minor 1/64 hold for every listed parameter. The B_d types use the displayed weighted monomial order.',
 'limitations':['Actual commutators with a nonzero L1 tensor L2 component remain in this projection.','Other projections, rank-five systems, independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_segre_two_squares_external_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: two-square Segre external chart; three families, six isolated types, weighted PBW and full automorphisms')
if __name__=='__main__':main()
