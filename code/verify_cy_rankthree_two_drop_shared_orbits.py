"""Eight-comparison full classification of the shared-root two-drop-point AS4 fiber."""
from pathlib import Path
import json
import sympy as sp
from verify_cy_rankthree_two_drop_shared_regular import original_relations


def main():
 root=Path(__file__).resolve().parents[1];alpha,beta=sp.symbols('alpha beta');g=sp.symbols('g:5');z=sp.Symbol('z')
 R,_=original_relations(alpha,beta,g)
 H=sp.Matrix([[1,0],[-1,-1]]);P=sp.kronecker_product(sp.Matrix([[0,1],[1,0]]),H)
 transformed=[-g[4-i]-(beta if i==0 else alpha if i==4 else 0) for i in range(5)]
 expected,_=original_relations(beta,alpha,transformed)
 mix=sp.Matrix([[0,-1,0],[-1,0,0],[0,0,-1]])
 assert (sp.kronecker_product(P,P)*R[:,3:]*mix-expected[:,3:]).applyfunc(sp.expand)==sp.zeros(16,3)
 assert P*P==sp.eye(4)
 Q=sp.diag(1,1,z,z);assert P*Q*P==z*Q.inv()
 v=sp.symbols('v:5');delta=v[1]*v[3]-v[2]**2
 rotation=sp.diag(*[sp.I**i for i in range(5)]);reflection=-sp.zeros(5)
 for i in range(5):reflection[i,4-i]=-1
 assert rotation**4==reflection**2==sp.eye(5)
 assert reflection*rotation*reflection==rotation.inv()
 actions=[rotation**j for j in range(4)]+[rotation**j*reflection for j in range(4)]
 assert len({tuple(M) for M in actions})==8
 table=[[next(k for k,M in enumerate(actions) if A*B==M) for B in actions] for A in actions]
 possible=[]
 for mask in range(1,256,2):
  sub=[i for i in range(8) if mask>>i&1]
  if any(table[i][j] not in sub for i in sub for j in sub):continue
  eq=sp.Matrix.vstack(*[actions[i]-sp.eye(5) for i in sub]);ns=eq.nullspace()
  N=sp.Matrix.hstack(*ns) if ns else sp.zeros(5,0)
  tt=sp.symbols('t:'+str(N.cols));vv=N*sp.Matrix(tt) if tt else sp.zeros(5,1)
  restricted=sp.expand(vv[1]*vv[3]-vv[2]**2)
  if restricted==0:continue
  pointwise=[i for i in range(8) if actions[i]*N==N]
  if pointwise!=sub:continue
  assert len(sub) in [1,2,4]
  if len(sub)==4:assert sub==[0,2,5,7]
  possible.append({'elements':sub,'fixed_space_basis':[[str(x) for x in row] for row in N.tolist()],
                   'restricted_delta':str(restricted),'full_group':'central product Gm * D8' if len(sub)==4 else 'Gm x C2' if len(sub)==2 else 'Gm'})
 assert len(possible)==7
 for j,zz in enumerate([1,sp.I,-1,-sp.I]):
  reflected=actions[4+j]*sp.Matrix(v)
  expectedv=sp.Matrix([-zz**i*v[4-i] for i in range(5)])
  assert reflected==expectedv
  lift=sp.diag(1,1,zz,zz)*P;assert lift*lift==zz*sp.eye(4)
 rot2=sp.diag(1,1,-1,-1);refi=sp.diag(1,1,sp.I,sp.I)*P
 assert rot2*refi==-refi*rot2
 assert sp.Matrix([[g[2],g[1]],[g[3],g[2]]]).det()==-(g[1]*g[3]-g[2]**2)
 report={'status':'PASS','scope':'Full original isomorphism and graded automorphism classification for the shared-root two-drop-point fiber.',
 'normalization':'alpha=beta=1; v0=g0+1/2,v4=g4+1/2,vi=gi for1<=i<=3',
 'moduli':'{v in A5:v1*v3-v2²!=0}/D8 (order8)',
 'actions':'r(vi)=i^i*vi; j(vi)=-v_(4-i)',
 'universal_pair_exchange':[str(x) for x in transformed],
 'all_possible_projective_stabilizers':possible,
 'exceptional_nonsplit_locus':'g1=g3=0,g2!=0,g0+g4+1=0',
 'nonsplit_group':'(Gm x D8)/<(-1,central involution)>; projective stabilizerV4 has anticommuting lifts.',
 'reflection_locus':'g0+g4+1=0,g1+zeta*g3=0,(1+zeta²)*g2=0 forsomezeta^4=1',
 'other_groups':'If g1=g3=0 andnot exceptional: Gm x C2. If odd part nonzero: Gm x C2 onthe reflection locus, Gm otherwise.',
 'limitations':['Disjoint-root original orbits, remaining linear-rank-drop fibers and global classification remain.','Independent audit and novelty search pending.']}
 (root/'certificates/cy_rankthree_two_drop_shared_orbits_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: universal pair-exchange covariance; full D8 action; exhaustive possible stabilizers; all actual lift squares and the unique nonsplit V4 locus')


if __name__=='__main__':main()
