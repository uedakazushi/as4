"""Exact symmetric-block rank formula for the quarter-turn alternating middle tensor."""
from pathlib import Path
from itertools import combinations
import json,sympy as s
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_symmetric_rank_exact'

def main():
 J=s.diag(*[s.Matrix([[0,1],[-1,0]])for _ in range(3)]);beta=J.inv();records=[];allowed={}
 for c in range(7):
  ranks=[]
  for rankC in range(0,c+1,2):
   if rankC<2*c-6:continue
   k=rankC//2;indices=list(range(2*k))+[2*j for j in range(k,k+c-rankC)];assert len(indices)==c and len(set(indices))==c and all(i<6 for i in indices)
   cols=s.eye(6)[:,indices];other=[i for i in range(6)if i not in indices];projection=s.eye(6)[other,:]
   actualC=(cols.T*beta*cols).rank();actualSS=(projection*J*projection.T).rank();assert actualC==rankC and actualSS==6-2*c+rankC
   ranks.append(actualSS);records.append({'commutator_dimension':c,'restricted_symplectic_rank':rankC,'symmetric_block_rank':actualSS,'canonical_C_basis_indices':indices})
  allowed[c]=sorted(ranks)
 assert allowed=={0:[6],1:[4],2:[2,4],3:[0,2],4:[0,2],5:[0],6:[0]}
 p=s.symbols('p:6');Omega=s.zeros(4)
 for val,(i,j)in zip(p,combinations(range(4),2)):Omega[i,j]=val;Omega[j,i]=-val
 pf=p[0]*p[5]-p[1]*p[4]+p[2]*p[3];assert s.expand(Omega.det()-pf*pf)==0
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'For scalar +/-i, rSS=6-2c+rank(beta restricted to C), with C=R intersection wedge²V. In particular c1 has rSS4 and c0 has rSS6. A nondecomposable unique commutator in c1 forces at least four linear syzygies.',
 'all10_canonical_symplectic_positions':records,'allowed_symmetric_ranks':allowed,'unique_commutator_full_support_test':{'Pfaffian':str(pf),'determinant_equals_pfaffian_square':True},
 'limitations':['The general formula is proved by symplectic orthogonals in the manuscript; canonical finite checks are not an independent audit.','The rank table gives linear-algebra possibilities, not existence in every commutator stratum.','c1 height2/3, c0, other global strata, independent audit and novelty remain open.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: exact rank formula in all10 symplectic positions, c1 rank4/c0 rank6 forced, universal4x4 commutator Pfaffian identity')
if __name__=='__main__':main()
