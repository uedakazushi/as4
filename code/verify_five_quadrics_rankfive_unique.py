"""Exact finite identities for uniqueness of a rank-five relation on five quadrics.
The UFD and pencil arguments are proved in the accompanying text.
"""
from pathlib import Path
import json
import sympy as s

def matrix(poly, variables):
 return s.hessian(poly,variables)/2

def main():
 a,b,z=s.symbols('a b z'); Q=s.symbols('Q:5'); t=s.symbols('t')
 A3=matrix(Q[0]*Q[2]-Q[1]**2,Q)
 other=matrix(Q[0]*Q[4]-Q[3]**2,Q)
 assert A3.rank()==other.rank()==3 and (A3+other).rank()==4
 # The leading coefficient of det(A5+t A3) depends only on its lower block.
 aa=s.symbols('a:15'); A5=s.zeros(5); k=0
 for i in range(5):
  for j in range(i,5):A5[i,j]=A5[j,i]=aa[k];k+=1
 # Multilinearity in the first three rows computes the degree-three term directly.
 lead=A5.copy();lead[:3,:]=A3[:3,:]
 assert s.expand(lead.det()-A3[:3,:3].det()*A5[3:,3:].det())==0
 # D=0 produces Sym²(a,b)+span(az,bz), with an actual rank-four relation.
 U0=[a*a,a*b,b*b,a*z,b*z]
 F0=Q[0]*Q[4]-Q[1]*Q[3]
 assert s.expand(F0.subs(dict(zip(Q,U0))))==0 and matrix(F0,Q).rank()==4
 # D rank one produces Sym²(a,b)+span(az,z²), with two rank-three relations.
 U1=[a*a,a*b,b*b,a*z,z*z]
 F1=Q[0]*Q[4]-Q[3]**2
 assert s.expand(F1.subs(dict(zip(Q,U1))))==0 and matrix(F1,Q).rank()==3
 assert (A3+matrix(F1,Q)).rank()==4
 report={'status':'PASS','scope':'Five independent quadrics in four variables with a rank-five quadratic relation have exactly one quadratic relation, up to scalar.',
 'identities':{'two_rank_three_relations_sum_rank':4,'pencil_t3_coefficient':'det(A3_nonzero_block)*det(D2)',
 'rank_zero_lower_block_forced_relation_rank':4,'rank_one_lower_block_forced_second_relation_rank':3,'last_sum_rank':4},
 'proof_dependencies':['The sixteen rank-four marked projection classification excludes coexistence of ranks four and five.','Rank-three relations have image Sym²(L) for a two-plane L, by UFD.','Polynomial pencil root existence and the two UFD cases are proved in the text.'],
 'limitations':['Does not classify five-dimensional systems with a unique rank-five relation.','No additional AS existence or regularity conclusion.','Independent audit, novelty search and global classification remain incomplete.']}
 root=Path(__file__).resolve().parents[1]
 (root/'certificates/five_quadrics_rankfive_unique_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: rank-three pencil identities and both forced rank-four obstructions for rank-five uniqueness')
if __name__=='__main__':main()
