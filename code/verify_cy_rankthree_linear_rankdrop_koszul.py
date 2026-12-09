"""Weighted degeneration proves Koszulity for both remaining linear-rank-drop pencils."""
from pathlib import Path
import json
import sympy as sp
from verify_cy_rankthree_linear_rankdrop import models,relation_data,ETA
from verify_cy_rankthree_dual_clifford import commutator_matrix,cubic_minor_matrix


def main():
 root=Path(__file__).resolve().parents[1];lam=sp.Symbol('lambda');weights=[int(i//4<2)+int(i%4<2) for i in range(16)];reports=[]
 for name,A,C,B,_ in models()[-2:]:
  L,R=relation_data(A,C,lam*B);L0,R0=relation_data(A,C,0);initial=sp.zeros(16,8);leading_weights=[]
  for j in range(8):
   w=max(weights[i] for i in range(16) if R[i,j]!=0);leading_weights.append(w)
   for i in range(16):
    if weights[i]==w:initial[i,j]=R[i,j]
  assert initial==R0
  N,_=cubic_minor_matrix(commutator_matrix(L.subs(lam,1)));_,cols=N.rref()
  if name=='disjoint_family':cols=[0,1,2,8]
  det=sp.factor(N[:,list(cols)].det());assert det!=0
  if name=='disjoint_family':assert all(f in [ETA-2,ETA+2] for f,e in sp.factor_list(det)[1])
  else:assert det.is_Rational
  N0,_=cubic_minor_matrix(commutator_matrix(L0));assert N0.rank()==4
  reports.append({'name':name,'A':str(A),'C':str(C),'B':str(B),'parameter_domain':'eta²!=4' if name=='disjoint_family' else 'fixed model',
                  'generator_weights':[1,1,0,0],'leading_relation_weights':leading_weights,
                  'initial_relation_matrix':[[str(x) for x in row] for row in initial.tolist()],
                  'exact_initial_matrix_equals_two_drop_matrix':True,
                  'original_cubic_surjectivity_columns':list(cols),'original_cubic_surjectivity_minor':str(det),
                  'full_Hilbert_identity':'H_D=H_D0=(1+t)^2/(1-t)^2, from the nonsquare rank-drop criterion, not finite-degree inference.',
                  'Koszul_proof':'D0 is Koszul by117; the graded surjectionD0->gr_weightD is an isomorphism in everydegree bythe full Hilbert identity; the finite-in-each-internal-degree bar spectral sequence givesD Koszul.'})
 report={'status':'PASS','scope':'Both remaining nonsquare linear-rank-drop D ranges, includingeta=0 andall eta²!=4.',
         'models':reports,'limitations':['Original finite-dual regularity and coefficient orbits remain.','Independent audit and novelty search pending.']}
 (root/'certificates/cy_rankthree_linear_rankdrop_koszul_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: universal weighted leading relations, complete parameter-domain minors and exact two-drop-point degenerations')


if __name__=='__main__':main()
