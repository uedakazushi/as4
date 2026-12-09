"""Complete marked triangle support: all coefficient branches, AS4 family, isomorphisms."""
from pathlib import Path
from itertools import combinations,permutations,product
from functools import lru_cache
import json
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_triangle_support_complete'

def canonical(alpha,beta):
 R=s.zeros(16,6)
 for k,v in {0:1,5:1,10:-1}.items():R[k,0]=v
 R[1,1]=R[4,1]=1
 for k,v in {2:alpha,8:-alpha,6:beta,9:-beta}.items():R[k,2]=v
 for j in range(3):R[12+j,3+j]=1;R[4*j+3,3+j]=-s.I if j<2 else s.I
 return R

def contained(F,alpha,beta):
 # Exact polynomial equations for membership in canonical(alpha,beta).
 for col in range(F.cols):
  v=F[:,col]
  conditions=[v[0]-v[5],v[0]+v[10],v[1]-v[4],v[2]+v[8],v[6]+v[9],beta*v[2]-alpha*v[6],v[3]+s.I*v[12],v[7]+s.I*v[13],v[11]-s.I*v[14],v[15]]
  assert all(s.expand(q)==0 for q in conditions)

def main():
 src=json.loads((ROOT/'certificates/scalar_quarter_four_point_projection_kernels_certificate.json').read_text());assert src['status']=='PASS';rec=next(r for r in src['all10_support_charts']if r['case']=='triangle');assert rec['kernel_dimension']==10
 t=s.symbols('t:10');u=s.symbols('u:10');D=s.diag(*([1]*5+[-s.I]*6));C0=D*s.Matrix(rec['B'])*D;units=[]
 for v in t:
  co=[q for q in C0.diff(v)if q];unit=s.I if any(s.im(q)!=0 for q in co)else s.S.One;assert all(s.im(q/unit)==0 for q in co);units.append(unit)
 C0=C0.subs({v:v/uu for v,uu in zip(t,units)},simultaneous=True).applyfunc(s.expand)
 selected=[(0,1),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4),(1,8)]
 Q=s.Matrix([C0[j,k]for j,k in selected]).jacobian(t);assert Q.det()!=0
 C=C0.subs(dict(zip(t,Q.inv()*s.Matrix(u))),simultaneous=True).applyfunc(s.expand);assert [C[j,k]for j,k in selected]==list(u)
 B=(D.inv()*C*D.inv()).applyfunc(s.expand);a,b,c,d=Y;quad=[a*c-a*b,a*d,b*c-a*b,b*d,c*d];Z=s.Matrix.hstack(*map(tensor_quad,quad),*K);assert cyclic(s.Matrix(list(Z*B*Z.T)),s.I).applyfunc(s.expand)==s.zeros(256,1)
 rr,*_=ring(u,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==144
 def primitive(p):return rr.from_expr(s.Poly(p.as_expr(),*u,domain=s.QQ).primitive()[1].as_expr())
 pp=[primitive(pf(ix))for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[primitive(sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero))for k in range(6)]
 proof=json.loads((ROOT/'research_inputs/scalar_quarter_triangle_support_witness.json').read_text());assert proof['variables']==list(map(str,u))and proof['pf_indices']==[list(ix)for ix in indices]
 assert proof['saturation_cubic']==0 and proof['saturation_exponent']==2 and proof['zero_cubic']==5 and proof['zero_exponent']==2
 zero=[rr.from_expr(s.sympify(q))for q in proof['zero_witness']];assert len(zero)==144 and sum((p*q for p,q in zip(pp,zero)),rr.zero)==H[5]**2
 F=[rr.from_expr(s.sympify(q))for q in proof['saturation_generators']];W=proof['saturation_witness'];assert len(F)==16 and len(W)==144 and all(len(row)==16 for row in W)
 for k,f in enumerate(F):
  coeff=[rr.from_expr(s.sympify(row[k]))for row in W];assert sum((p*q for p,q in zip(pp,coeff)),rr.zero)==f*H[0]**2
 print('ALL17_UNIVERSAL_PFAFFIAN_IDENTITIES_PASS',flush=True)
 # S3 on a,b,c fixes d and acts transitively on both sets of three edges.
 edges=list(combinations(range(4),2));embedding=s.Matrix.vstack(s.Matrix([[-1,0,-1,0,0]]),s.eye(5));actions=[]
 for target in range(6):
  source=0 if target in [0,1,3]else 5
  perm=next(p+(3,)for p in permutations((0,1,2))if tuple(sorted(((p+(3,))[edges[target][0]],(p+(3,))[edges[target][1]])))==edges[source])
  PQ=s.zeros(6);PK=s.zeros(6)
  for j,(aa,bb)in enumerate(edges):
   k=edges.index(tuple(sorted((perm[aa],perm[bb]))));PQ[k,j]=1;PK[k,j]=1 if perm[aa]<perm[bb]else -1
  PS=(PQ*embedding)[1:,:];assert PQ*embedding==embedding*PS and PS.det()!=0
  P=s.diag(PS,PK);Cp=(P*C*P.T).applyfunc(s.expand);uu=[Cp[j,k]for j,k in selected]
  assert(C.subs(dict(zip(u,uu)),simultaneous=True)-Cp).applyfunc(s.expand)==s.zeros(11)
  hp=H[source].compose({v:rr.from_expr(q)for v,q in zip(rr.gens,uu)});mon=next(iter(H[target]));scale=hp.get(mon,rr.domain.zero)/H[target][mon];assert scale!=0 and hp==scale*H[target]
  actions.append({'target':target,'source':source,'permutation':perm,'substitution':list(map(str,uu)),'scalar':str(scale)})
 print('S3_ALL_CUBIC_COMPONENTS_PASS',flush=True)
 # Exhaustion is the elementary pointwise case split written in the proof.
 z=s.symbols('z');G_A=s.Matrix([[-1,0,-1],[1,0,-1],[0,1,1]]);G_B=s.Matrix([[1,0,-1],[0,-1,1],[0,1,1]]);G_C=s.Matrix([[0,-1,1],[1,0,-1],[0,1,1]])
 branches=[('A',[z,-z,z,2,0,0,2,2,0,1],G_A,z-2,-z-2),('B',[z,-z,z,2*z+2,0,0,-2,2,0,1],G_B,z+1,-1),('C',[-z,4-z,z,-2,0,0,-2,-2,0,1],G_C,z-4,-z),('B_inf',[1,-1,1,2,0,0,0,0,0,0],G_B,1,0)];branch_records=[]
 for name,vals,G,alpha,beta in branches:
  sub=dict(zip(u,vals));assert all(s.expand(f.as_expr().subs(sub,simultaneous=True))==0 for f in F)
  assert all(s.expand(p.as_expr().subs(sub,simultaneous=True))==0 for p in pp)
  BB=B.subs(sub,simultaneous=True);G4=s.diag(G,s.ones(1));R=s.kronecker_product(G4.inv(),G4.inv())*Z*BB;contained(R,alpha,beta)
  hs=[s.factor(h.as_expr().subs(sub,simultaneous=True))for h in H];assert hs[0]!=0
  branch_records.append({'case':name,'coefficients':list(map(str,vals)),'G':G.tolist(),'alpha':str(alpha),'beta':str(beta),'cubics':list(map(str,hs))})
 print('ALL_FOUR_BRANCHES_AND_CANONICAL_RELATIONS_PASS',flush=True)
 # A homogeneous family including the formerly infinite B branch.
 alpha,beta=s.symbols('alpha beta');vals=[-alpha-beta,alpha+beta,-alpha-beta,-2*alpha,0,0,-2*beta,2*beta,0,beta];sub=dict(zip(u,vals));BB=B.subs(sub,simultaneous=True);G4=s.diag(G_B,s.ones(1))
 R=s.kronecker_product(G4.inv(),G4.inv())*Z*BB;contained(R,alpha,beta)
 h0=s.factor(H[0].as_expr().subs(sub,simultaneous=True));assert s.expand(h0+4*(alpha+beta)*(alpha-beta)**2)==0
 assert all(s.expand(p.as_expr().subs(sub,simultaneous=True))==0 for p in pp)
 Rcan=canonical(alpha,beta);rho=s.diag(-1,-1,1);sigma=s.diag(s.I,s.I,-s.I)
 # The twist of the three-generator part has the commutative CI as quadratic dual.
 R3=Rcan.extract([4*j+k for j in range(3)for k in range(3)],range(3));tw=s.kronecker_product(s.eye(3),rho)*R3
 X,Yy,Zz=s.symbols('X Y Z');q=[X**2-Zz**2,Yy**2-Zz**2,Zz*(beta*X-alpha*Yy)]
 dual=s.zeros(9,6)
 for col,(j,k)in enumerate(combinations(range(3),2)):dual[3*j+k,col]=1;dual[3*k+j,col]=-1
 dual[0,3]=1;dual[8,3]=-1;dual[4,4]=1;dual[8,4]=-1
 dual[2,5]=dual[6,5]=beta;dual[5,5]=dual[7,5]=-alpha
 assert (tw.T*dual).applyfunc(s.expand)==s.zeros(3,6)
 assert s.expand((alpha**2-beta**2)*Zz**3-(beta**2*Zz*q[0]-alpha**2*Zz*q[1]-(beta*X+alpha*Yy)*q[2]))==0
 # rho and sigma preserve the three relation subspace, with explicit signs/scalars.
 assert s.kronecker_product(rho,rho)*R3==R3*s.diag(1,1,-1)
 assert s.kronecker_product(sigma,sigma)*R3==-R3*s.diag(1,1,-1)
 boundary=[]
 for av,bv in [(1,1),(1,-1)]:
  RC=Rcan.subs({alpha:av,beta:bv});M=s.kronecker_product(s.eye(4),RC).row_join(s.kronecker_product(RC,s.eye(4)));rank=len(DomainMatrix.from_Matrix(M.applyfunc(s.expand)).convert_to(s.QQ_I).rref()[1]);assert rank==43;boundary.append({'alpha':av,'beta':bv,'A3':64-rank})
 print('TWIST_CI_ORE_IDENTITIES_AND_TWO_BAD_BOUNDARIES_PASS',flush=True)
 # Every possible isomorphism is reduced in the proof to these eight matrices.
 iso=[]
 for swap in [False,True]:
  for e1,e2 in product([-1,1],repeat=2):
   G2=s.Matrix([[e1,0],[0,e2]])if not swap else s.Matrix([[0,e2],[e1,0]])
   G=s.diag(G2,s.ones(1),s.ones(1));ap,bp=(e1*alpha,e2*beta)if not swap else(e2*beta,e1*alpha)
   contained(s.kronecker_product(G,G)*Rcan,ap,bp)
   iso.append({'swap':swap,'signs':[e1,e2],'matrix':G.tolist(),'alpha_prime':str(ap),'beta_prime':str(bp),'stabilizer_equation':str(s.factor(alpha*bp-beta*ap))})
 counts={}
 for name,av,bv,expected in [('generic',1,2,2),('zero',1,0,4),('imaginary',1,s.I,4)]:
  group=[]
  for act in iso:
   eq=s.sympify(act['stabilizer_equation'],locals={'alpha':alpha,'beta':beta}).subs({alpha:av,beta:bv})
   if s.expand(eq)==0:group.append(s.Matrix(act['matrix']))
  assert len(group)==expected
  orders=[next(n for n in range(1,5)if g**n==s.eye(4))for g in group]
  assert max(orders)==(4 if name=='imaginary'else 2);counts[name]={'components':len(group),'finite_orders':orders}
 ap,bp=s.symbols('alpha_prime beta_prime');num=alpha**2*beta**2*(ap**2-bp**2)**2-ap**2*bp**2*(alpha**2-beta**2)**2;factor=s.factor(num);assert s.expand(num-(alpha*bp-ap*beta)*(alpha*bp+ap*beta)*(beta*bp-alpha*ap)*(beta*bp+alpha*ap))==0
 print('ALL_EIGHT_ISOMORPHISM_ACTIONS_AND_AUT_GROUPS_PASS',flush=True)
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Complete marked triangle-support c1 classification for scalar Nakayama +/-i: one affine-line family for each sign, all coefficient branches, regularity, parameter identifications and graded automorphisms.','selected_coordinates':selected,'coordinate_determinant':str(Q.det()),'C':C.tolist(),'primitive_cubics':[str(h.as_expr())for h in H],'nonzero_pf_indices':indices,'saturation_generators':[str(f.as_expr())for f in F],'saturation_power':2,'component_actions':actions,'branches':branch_records,'homogeneous_B_coefficients':list(map(str,vals)),'canonical_relation_matrix':Rcan.tolist(),'uniform_nonzero_cubic':str(h0),'dual_CI':list(map(str,q)),'excluded_projective_parameters':boundary,'isomorphism_actions':iso,'isomorphism_invariant':'theta=alpha^2*beta^2/(alpha^2-beta^2)^2 in k; projective parameter [alpha:beta] with alpha^2!=beta^2 modulo signs and exchange.','invariant_cross_difference_factor':str(factor),'automorphism_groups':counts,'full_automorphism_description':'Gm^2 times C2 generically, C2xC2 at theta=0, C4 at theta=-1/4.','limitations':['Other marked supports, remaining six-edge coefficients, non-four-independent-point bases, c0 and global strata remain open.','Independent audit and novelty search remain pending.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=str)+'\n');print('PASS: complete triangle coefficient and regular-family classification')
if __name__=='__main__':main()
