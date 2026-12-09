"""Universal rank-one pairing identity and dimension obstruction for scalar +/-i c=1 height4."""
from pathlib import Path
from itertools import combinations,combinations_with_replacement
import json,sympy as s
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_commutator_height'

def main():
 x=s.symbols('x:4');z=s.symbols('z:4');pairs=list(combinations_with_replacement(range(4),2));C=s.Matrix(4,10,s.symbols('c:40'));beta=s.Matrix(z)*s.Matrix(z).T
 quadrics=[sum(C[j,k]*x[a]*x[b]for k,(a,b)in enumerate(pairs))for j in range(4)]
 contracted=C*s.Matrix([beta[a,b]for a,b in pairs]);evaluated=s.Matrix([f.subs(dict(zip(x,z)))for f in quadrics]);assert (contracted-evaluated).applyfunc(s.expand)==s.zeros(4,1)
 assert all(beta.extract(I,J).det()==0 for I in combinations(range(4),2)for J in combinations(range(4),2))
 t=s.symbols('t');hilbert=s.Poly((1+t)**4,t);assert [hilbert.nth(j)for j in range(5)]==[1,4,6,4,1]
 # All integral possibilities left by the syzygy bound and quarter-turn contraction theorem.
 cases=[]
 for r in [2,4]:
  allowed=[m for m in range(2,5)if 5-r<=m*(m-1)//2 and m<=2]
  if r==2:assert not allowed;reason='radical dimension3 forces m>=3, contradicting syzygy dimension<=2'
  else:
   assert allowed==[2]and max(m+(5-r)for m in allowed)==3;reason='rank4 image lies in W*V with dimW2; one extra quadric gives ideal height<=3'
  cases.append({'SS_rank':r,'remaining_m_under_height4':allowed,'contradiction':reason})
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Any five independent quadrics of height4 in four variables have at most two linear syzygies; scalar +/-i c1 symmetric projections therefore have height2 or3.',
 'universal_rank_one_pairing_identity':{'generic_quadrics':list(map(str,quadrics)),'contracted_values':list(map(str,contracted)),'all_rank_one2minors_zero':True},'Artin_quadratic_CI_hilbert':[1,4,6,4,1],'all_dimension_cases':cases,
 'limitations':['The Artin complete-intersection perfect-pairing and syzygy-identification arguments are proved in the manuscript; this finite identity check is not an independent proof audit.','Height3 is not excluded: a finite projective base scheme remains possible. Height2 and height3 coefficient classifications, c0, other global strata and novelty remain open.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: universal rank-one pairing/evaluation identity, quadratic CI Hilbert series and every c1 contraction-dimension case; height4 excluded without Lefschetz assumptions')
if __name__=='__main__':main()
