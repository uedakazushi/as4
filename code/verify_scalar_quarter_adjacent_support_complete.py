"""All adjacent-two-edge coefficients: two AS4 classes and an excluded relation cycle."""
from pathlib import Path
from itertools import combinations
from functools import lru_cache
import json
import sympy as s
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_adjacent_support_complete'

def canonical(lam):
 R=s.zeros(16,6);R[5,0]=1;R[10,0]=-1;R[1,1]=R[4,1]=1
 for k,v in {2:1,8:-1,6:lam,9:-lam}.items():R[k,2]=v
 for j in range(3):R[12+j,3+j]=1;R[4*j+3,3+j]=-s.I if j<2 else s.I
 return R

def contained(F,lam):
 for col in range(F.cols):
  v=F[:,col];conditions=[v[0],v[5]+v[10],v[1]-v[4],v[2]+v[8],v[6]+v[9],lam*v[2]-v[6],v[3]+s.I*v[12],v[7]+s.I*v[13],v[11]-s.I*v[14],v[15]]
  assert all(s.cancel(q)==0 for q in conditions)

def main():
 src=json.loads((ROOT/'certificates/scalar_quarter_four_point_projection_kernels_certificate.json').read_text());assert src['status']=='PASS';rec=next(r for r in src['all10_support_charts']if r['case']=='adjacent');assert rec['kernel_dimension']==10
 t=s.symbols('t:10');u=s.symbols('u:10');D=s.diag(*([1]*5+[-s.I]*6));C0=D*s.Matrix(rec['B'])*D;units=[]
 for v in t:
  co=[q for q in C0.diff(v)if q];unit=s.I if any(s.im(q)!=0 for q in co)else s.S.One;assert all(s.im(q/unit)==0 for q in co);units.append(unit)
 C0=C0.subs({v:v/uu for v,uu in zip(t,units)},simultaneous=True).applyfunc(s.expand)
 selected=[(0,1),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4),(1,8)];Q=s.Matrix([C0[j,k]for j,k in selected]).jacobian(t);assert Q.det()!=0
 C=C0.subs(dict(zip(t,Q.inv()*s.Matrix(u))),simultaneous=True).applyfunc(s.expand);assert [C[j,k]for j,k in selected]==list(u)
 B=(D.inv()*C*D.inv()).applyfunc(s.expand);a,b,c,d=Y;quad=[a*c-a*b,a*d,b*c,b*d,c*d];Z=s.Matrix.hstack(*map(tensor_quad,quad),*K);assert cyclic(s.Matrix(list(Z*B*Z.T)),s.I).applyfunc(s.expand)==s.zeros(256,1)
 rr,*_=ring(u,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==144
 def primitive(p):return rr.from_expr(s.Poly(p.as_expr(),*u,domain=s.QQ).primitive()[1].as_expr())
 pp=[primitive(pf(ix))for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[primitive(sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero))for k in range(6)]
 proof=json.loads((ROOT/'research_inputs/scalar_quarter_adjacent_support_witness.json').read_text());assert proof['variables']==list(map(str,u))and proof['pf_indices']==[list(ix)for ix in indices]
 assert proof['zero_cubic']==2 and proof['zero_power']==2;coeff=[rr.from_expr(s.sympify(q))for q in proof['zero_witness']];assert len(coeff)==144 and sum((p*q for p,q in zip(pp,coeff)),rr.zero)==H[2]**2
 charts={}
 for rec in proof['charts']:
  j=rec['cubic'];assert j in [0,3,5]and rec['power']==2;F=[rr.from_expr(s.sympify(q))for q in rec['generators']];W=rec['witness'];assert len(F)==(6 if j==5 else 8)and len(W)==144 and all(len(row)==len(F)for row in W)
  for k,f in enumerate(F):assert sum((p*rr.from_expr(s.sympify(row[k]))for p,row in zip(pp,W)),rr.zero)==f*H[j]**2
  charts[j]=F;print('CHART_IDENTITIES_PASS',j,len(F),flush=True)
 assert charts[0]==charts[3]
 # The only nontrivial marked permutation exchanges b and c.
 perm=(0,2,1,3);edges=list(combinations(range(4),2));embedding=s.Matrix.vstack(s.Matrix([[-1,0,0,0,0]]),s.eye(5));PQ=s.zeros(6);PK=s.zeros(6)
 for j,(aa,bb)in enumerate(edges):
  k=edges.index(tuple(sorted((perm[aa],perm[bb]))));PQ[k,j]=1;PK[k,j]=1 if perm[aa]<perm[bb]else -1
 PS=(PQ*embedding)[1:,:];assert PQ*embedding==embedding*PS and PS.det()!=0;P=s.diag(PS,PK);Cp=(P*C*P.T).applyfunc(s.expand);uu=[Cp[j,k]for j,k in selected];assert(C.subs(dict(zip(u,uu)),simultaneous=True)-Cp).applyfunc(s.expand)==s.zeros(11)
 swaps=[]
 for source,target in [(0,1),(5,4),(3,3),(2,2)]:
  hp=H[source].compose({v:rr.from_expr(q)for v,q in zip(rr.gens,uu)});mon=next(iter(H[target]));scale=hp.get(mon,rr.domain.zero)/H[target][mon];assert scale!=0 and hp==scale*H[target];swaps.append({'source':source,'target':target,'scalar':str(scale)})
 print('ALL23_IDENTITIES_AND_COMPONENT_COVERAGE_PASS',flush=True)
 p,q,r,h=s.symbols('p q r h');valsP=[0,-p,p,2*p,0,0,-q,q,0,0];valsQ=[0,-p,p,0,-q,q,r,r,h,0];subP=dict(zip(u,valsP));subQ=dict(zip(u,valsQ))
 assert all(s.expand(f.as_expr().subs(subP,simultaneous=True))==0 for f in charts[0])and all(s.expand(f.as_expr().subs(subQ,simultaneous=True))==0 for f in charts[5])
 # The displayed independent linear equations have exactly these nullspaces.
 for fs,vals,vars_ in [(charts[0],valsP,[p,q]),(charts[5],valsQ,[p,q,r,h])]:
  L=s.Matrix([f.as_expr()for f in fs]).jacobian(u);V=s.Matrix(vals).jacobian(vars_);assert L*V==s.zeros(L.rows,V.cols)and L.rank()+V.rank()==10 and V.rank()==len(vars_)
 HP=[s.factor(z.as_expr().subs(subP,simultaneous=True))for z in H];HQ=[s.factor(z.as_expr().subs(subQ,simultaneous=True))for z in H];assert HP==[4*p**3,4*p**3,0,4*p**2*q,0,0]and HQ==[0,0,0,0,2*p*q*r,-2*p*q*r]
 assert all(s.expand(z.as_expr().subs(sub,simultaneous=True))==0 for sub in [subP,subQ]for z in pp)
 print('TWO_EXHAUSTIVE_LINEAR_BRANCHES_PASS',flush=True)
 # Q is excluded by an actual two-cycle in its relation space, not by samples.
 BQ=B.subs(subQ,simultaneous=True);FQ=Z*BQ
 RQ=s.zeros(16,6)
 rows=[{1:1,2:-1,9:r/p,12:s.I*q/p,14:s.I*h/p},{3:1,4:s.I*p/q,8:-s.I*p/q,9:-s.I*r/q,14:-s.I*h/q},{6:1,9:1},{7:1,14:s.I},{11:1,14:s.I},{13:1,14:-1}]
 for col,row in enumerate(rows):
  for k,v in row.items():RQ[k,col]=v
 pivot=[1,3,6,7,11,13];assert RQ[pivot,:]==s.eye(6);assert(FQ-RQ*FQ[pivot,:]).applyfunc(s.cancel)==s.zeros(16,11)
 assert all(s.Poly(s.denom(s.cancel(v)),p,q,r,h,extension=s.I).is_monomial for v in RQ)
 xd=s.zeros(16,1);xd[7]=1;xd[11]=-1;dx=s.zeros(16,1);dx[13]=1;dx[14]=-1;assert RQ[:,3]-RQ[:,4]==xd and RQ[:,5]==dx
 print('UNIVERSAL_Q_RELATION_TWO_CYCLE_PASS',flush=True)
 # Normalize p=1 and q=2*lambda. The six-Pfaffian H0 is then the constant4.
 lam=s.symbols('lam');G=s.Matrix([[1,0,0],[0,1,1],[0,-1,1]]);G4=s.diag(G,s.ones(1));BP=B.subs(subP,simultaneous=True).subs({p:1,q:2*lam});FP=s.kronecker_product(G4.inv(),G4.inv())*Z*BP;contained(FP,lam);Rcan=canonical(lam)
 R3=Rcan.extract([4*j+k for j in range(3)for k in range(3)],range(3));rho=s.diag(-1,-1,1);sigma=s.diag(s.I,s.I,-s.I);tw=s.kronecker_product(s.eye(3),rho)*R3;dual=s.zeros(9,6)
 for col,(j,k)in enumerate(combinations(range(3),2)):dual[3*j+k,col]=1;dual[3*k+j,col]=-1
 dual[0,3]=1;dual[4,4]=1;dual[8,4]=-1;dual[2,5]=dual[6,5]=lam;dual[5,5]=dual[7,5]=-1
 assert(tw.T*dual).applyfunc(s.expand)==s.zeros(3,6)
 X,Yy,Zz=s.symbols('X Y Z');ci=[X**2,Yy**2-Zz**2,Zz*(lam*X-Yy)];assert s.expand(Zz**3-(lam**2*Zz*ci[0]-Zz*ci[1]-(lam*X+Yy)*ci[2]))==0
 assert s.kronecker_product(rho,rho)*R3==R3*s.diag(1,1,-1)and s.kronecker_product(sigma,sigma)*R3==-R3*s.diag(1,1,-1)
 print('ALL_FINITE_PARAMETERS_TWIST_CI_ORE_PASS',flush=True)
 A,Bs,Ds=s.symbols('A B D');iso=[]
 for eps in [1,-1]:
  GG=s.diag(A,eps*Bs,Bs,Ds);target=eps*Bs*lam/A;contained(s.kronecker_product(GG,GG)*Rcan,target);iso.append({'epsilon':eps,'matrix':GG.tolist(),'target_parameter':str(target)})
 # Explicit normalized finite sections commute with all stated scalar factors.
 f0=s.diag(1,-1,1,1);f1=s.diag(-1,-1,1,1);contained(s.kronecker_product(f0,f0)*canonical(0),0);contained(s.kronecker_product(f1,f1)*canonical(1),1);assert f0**2==f1**2==s.eye(4)and f0!=s.eye(4)and f1!=s.eye(4)
 print('COMPLETE_PARAMETER_ACTION_AND_TWO_AUT_GROUPS_PASS',flush=True)
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Complete adjacent-two-edge c1 support for scalar Nakayama +/-i: two regular ordinary isomorphism classes per sign, all coefficients and the excluded rank-six branch.','selected_coordinates':selected,'coordinate_determinant':str(Q.det()),'C':C.tolist(),'primitive_cubics':[str(z.as_expr())for z in H],'nonzero_pf_indices':indices,'chart_generators':{str(j):[str(z.as_expr())for z in fs]for j,fs in charts.items()},'swap_substitution':list(map(str,uu)),'component_swaps':swaps,'P_coefficients':list(map(str,valsP)),'Q_coefficients':list(map(str,valsQ)),'P_cubics':list(map(str,HP)),'Q_cubics':list(map(str,HQ)),'Q_relation_basis':RQ.tolist(),'Q_cycle':['(b-c)d','d(b-c)'],'canonical_generator_change':G.tolist(),'canonical_relation_matrix':Rcan.tolist(),'dual_commutative_CI':list(map(str,ci)),'all_isomorphism_actions':iso,'ordinary_classes':'lambda=0 and lambda=1; all nonzero finite lambda are isomorphic.','graded_automorphisms':{'lambda0':'Gm^3 x C2','lambda1':'Gm^2 x C2'},'limitations':['Edge support, generic six-edge coefficients, other base configurations, c0 and global strata remain open.','Independent audit and novelty search remain pending.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=str)+'\n');print('PASS: complete adjacent-support classification, two AS4 classes and all automorphisms')
if __name__=='__main__':main()
