"""Exact finite algebra checks for the nondegenerate five-quadric base theorem.
The saturation/degree argument is proved in the manuscript, not inferred from samples.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import json,sympy as s
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_nondegenerate_base_geometry'

def monomials(v,n):
 out=[]
 for inds in combinations_with_replacement(range(len(v)),n):
  exponent=tuple(inds.count(j)for j in range(len(v)))
  out.append(exponent)
 return out

def hilbert_from_gb(G,variables,through):
 leading=[p.monoms()[0]for p in G.polys]
 return [sum(not any(all(a>=b for a,b in zip(e,l))for l in leading)for e in monomials(variables,n))for n in range(through+1)]

def main():
 x,y,z=s.symbols('x y z');v=(x,y,z)
 cases={1:[x*y,x*z,y*y,y*z,z*z],2:[x*y,x*z,y*z,z*z,x*x-y*y],3:[x*y,x*z,y*z,x*x-y*y,x*x-z*z]}
 out=[]
 for rank,rels in cases.items():
  G=s.groebner(rels,*v,order='lex');hf=hilbert_from_gb(G,v,6)
  assert hf==([1,3]+[1]*5 if rank==1 else [1,3,1]+[0]*4)
  if rank==1:
   assert set(tuple(p.monoms()[0])for p in G.polys)=={(1,1,0),(1,0,1),(0,2,0),(0,1,1),(0,0,2)}
   assert all(G.reduce(t)[1]==0 for t in[y*y,y*z,z*z,x*y,x*z])
  else:
   assert all(G.reduce(s.prod(a**b for a,b in zip(v,e)))[1]==0 for e in monomials(v,3))
  # Products modulo I are the diagonal rank-r form times x^2.
  for j in range(3):
   for k in range(3):assert G.reduce(v[j]*v[k]-(x*x if j==k and j<rank else 0))[1]==0
  out.append({'multiplication_rank':rank,'relations':list(map(str,rels)),'groebner_basis':list(map(str,G)),'hilbert_0_to_6':hf,'global_conclusion':'all degrees >=2 have basis x^n'if rank==1 else 'all cubic monomials vanish, hence all degrees >=3 vanish'})
 a,b,c,d=s.symbols('a b c d');vv=(a,b,c,d)
 examples={'line_plus_two_points':[a*c,a*d,b*c,b*d,c*d], 'four_points_nonsaturated':[a*c,a*d,b*c,b*d,c*d-a*b], 'five_general_points':[a*c-a*b,a*d-a*b,b*c-a*b,b*d-a*b,c*d-a*b], 'five_points_four_coplanar':[a*c-a*b,a*d,b*c-a*b,b*d,c*d]}
 ex=[]
 for name,rels in examples.items():
  G=s.groebner(rels,*vv,order='lex');hf=hilbert_from_gb(G,vv,6)
  expected=[1,4,5,6,7,8,9]if name=='line_plus_two_points'else [1,4,5,4,4,4,4]if name=='four_points_nonsaturated'else [1,4,5,5,5,5,5]
  assert hf==expected
  if name=='four_points_nonsaturated':assert all(G.reduce(t*a*b)[1]==0 for t in vv)
  ex.append({'name':name,'relations':list(map(str,rels)),'hilbert_0_to_6':hf})
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Five independent quadrics in four variables whose saturated projective base has no linear equation. General geometry proved in manuscript; exact diagonal rank normal forms checked here.','three_variable_all_rank_cases':out,'sharp_examples':ex,'limitations':['The nondegenerate saturated base hypothesis is essential and is not proved for every scalar quarter-turn c1 target.','These commutative ideals and Hilbert calculations do not assert existence or regularity of AS algebras.','Independent audit and global classification remain incomplete.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: all three ranks of the three-variable multiplication form; global standard-monomial/cubic assertions; four sharp commutative examples. Geometry remains manuscript proof, not sampling.')
if __name__=='__main__':main()
