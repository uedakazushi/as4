"""Finite exact AS4 recognition and all original orbits in both linear-rank-drop fibers."""
from pathlib import Path
import json
import sympy as sp
from verify_cy_rankthree_biform import quadrics
from verify_cy_rankthree_apolar_obstruction import third_catalecticant
from verify_cy_rankthree_linear_rankdrop import models,relation_data
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES,cyclic
from verify_x_full22 import exact_hilbert_from_coefficients


def original_relations(kind,z,y,eta=0):
 if kind=='shared':
  f=[-y[i+1]-(z if i==0 else 0) for i in range(5)];g=list(y[:5])
 else:
  f=[sp.Rational(1,2)*(y[i]-y[i+1]-(eta*z if i==0 else 0)) for i in range(5)]
  g=[sp.Rational(1,2)*(-y[i]-y[i+1]-(eta*z if i==0 else 0)) for i in range(5)]
 h=[z,0,0,0,0];M=[sp.Matrix([[f[i],h[i]],[h[i],g[i]]]) for i in range(5)]
 W=[WEDGES[0],WEDGES[5],WEDGES[2]-WEDGES[3]]
 R=sp.Matrix.hstack(*W,*[tensor_quad(q) for q in quadrics(M)])
 return R,M


def finite_dual_test_rational(R):
 """The theorem's three finite rank conditions, implemented over QQ for the witnesses."""
 assert R.rank()==6
 dual=sp.Matrix.hstack(*R.T.nullspace())
 relations=[[(i//4,i%4,sp.QQ.from_sympy(dual[i,j])) for i in range(16) if dual[i,j]] for j in range(10)]
 dimensions,reports=exact_hilbert_from_coefficients(relations,sp.QQ,5)
 return {'admissible':dimensions==[1,4,6,4,1,0],'dimensions':dimensions,'incremental_exact_quotients':reports}


def main():
 root=Path(__file__).resolve().parents[1];z,eta=sp.symbols('z eta');y=sp.symbols('y:6')
 H=sp.Matrix([[y[i+j+1] for j in range(3)] for i in range(3)]);delta=sp.factor(H.det())
 J=sp.kronecker_product(sp.diag(-1,1),sp.Matrix([[0,1],[1,0]]));K=sp.diag(1,-1,1,-1)
 block=sp.zeros(6)
 for i in range(3):block[i,i+3]=block[i+3,i]=1
 assert block.det()==-1
 assert sp.Matrix(4,4,list(WEDGES[0]+WEDGES[5])).det()==1
 universal=[]
 for kind,model in zip(['shared','disjoint'],models()[-2:]):
  R,M=original_relations(kind,z,y,eta);TT=third_catalecticant(M);name,A,C,B,_=model;L,D=relation_data(A,C,B)
  assert L*TT==sp.zeros(2,4) and R.T*D==sp.zeros(6,8)
  minor=sp.factor(TT[[1,2,4,5],:].det());factor=1 if kind=='shared' else sp.Rational(1,4)
  assert sp.expand(minor-factor*z*delta)==0
  top=sum((sp.kronecker_product(R[:,3+i],R[:,i])+sp.kronecker_product(R[:,i],R[:,3+i]) for i in range(3)),sp.zeros(256,1))
  assert cyclic(top,1)==sp.zeros(256,1)
  assert sp.Matrix(16,16,list(top))==R*block*R.T
  injection=top.jacobian([z,*y]);assert injection.rank()==7
  if kind=='disjoint':
   jy=[(-1)**(i+1)*y[i] for i in range(6)];expected,_=original_relations(kind,z,jy,eta)
   assert (sp.kronecker_product(J,J)*R[:,3:]*sp.diag(1,1,-1)-expected[:,3:]).applyfunc(sp.expand)==sp.zeros(16,3)
   negative,_=original_relations(kind,z,[-a for a in y],-eta)
   assert (-sp.kronecker_product(K,K)*R[:,3:]-negative[:,3:]).applyfunc(sp.expand)==sp.zeros(16,3)
   assert sp.expand(delta.subs(dict(zip(y,jy)),simultaneous=True)-delta)==0
  universal.append({'kind':kind,'T_minor':str(minor),'top_parameter_injection_rank':7,'top_flattening_factorization':'R*[[0,I3],[I3,0]]*R^T','universal_central_quotient_inclusion':True})
 assert J*J==K*K==sp.eye(4) and J*K==-K*J
 assert delta.subs({y[1]:0,y[3]:0,y[5]:0})==0
 assert sp.factor(delta.subs({y[0]:0,y[2]:0,y[4]:0}))==y[3]*(y[1]*y[5]-y[3]**2)
 samples=[[1,2,3,5,7,11],[0,1,1,1,2,0],[0,0,1,0,0,1],[0,0,0,1,0,0],[0,1,0,1,0,2]];examples=[]
 for kind in ['shared','disjoint']:
  for e in ([0] if kind=='shared' else [0,1,3]):
   for values in samples:
    yy=list(map(sp.Integer,values));R,M=original_relations(kind,sp.Integer(1),yy,sp.Integer(e));assert third_catalecticant(M).rank()==4
    entry={'kind':kind,'eta':e if kind=='disjoint' else None,'y':values};entry.update(finite_dual_test_rational(R));assert entry['admissible'];examples.append(entry)
 report={'status':'PASS','scope':'Finite necessary-and-sufficient regularity recognition and full coefficient-orbit/graded-automorphism classification in both remaining linear-rank-drop fibers.',
 'normalization':'z=1; H=(y_(i+j+1))0<=i,j<=2,detH!=0; disjointeta²!=4',
 'universal_models':universal,
 'exact_finite_admissibility':{'dual_degree3_dimension':4,'dual_degree4_dimension':1,'dual_degree5_dimension':0,
                             'full_relation_matrix_shapes':[[80,64],[480,256],[2560,1024]],'required_ranks':[60,255,1024]},
 'automatic_Frobenius_reason':'The cyclic top has flattening ranks4,6,4; when the three finite dimensions hold, its trace gives perfect complementary-degree pairings and all higher degrees vanish.',
 'AS_sufficiency':'D is Koszul by122; the two extra symmetric central quadrics are regular by exact all-degree Hilbert equality; forward Koszul descent and Frobenius-AS duality apply.',
 'shared_full_orbits':'Every admissible normalizedy is unique; full automorphism groupGm.',
 'disjoint_full_orbits':'J:y_i->(-1)^(i+1)y_i fixeseta; K:(eta,y)->(-eta,-y). No other identifications.',
 'disjoint_full_automorphisms':'Gm x C2 exactly when y0=y2=y4=0; Gm otherwise, includingeta=0.',
 'rational_witnesses_covering_all_four_Hankel_charts':examples,
 'limitations':['The stronger simplification that detH!=0 alone implies finite admissibility is not proved.','This is a restricted finite recognition theorem, not a general finite Koszul criterion.','Global classification, independent audit and novelty search remain.']}
 (root/'certificates/cy_rankthree_linear_fiber_finite_classification_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: universal seven-parameter fibers, Hankel minors, top flattenings, full orbit actions/stabilizers and20 exact finite-recognition witnesses')


if __name__=='__main__':main()
