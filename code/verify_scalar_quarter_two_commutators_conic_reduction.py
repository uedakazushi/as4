"""Line-or-conic reduction and all four smooth-plane-conic projection kernels."""
from pathlib import Path
from itertools import combinations
import json,sympy as s
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_commutators_conic_reduction'
a,b,c,d=Y
CASES={'outside0':[a*b,a*c,a*d,b*b+c*d], 'outside1':[a*b,a*c,a*d,a*a+b*b+c*d], 'inside_rank2':[a*a,a*b,a*c,b*c+d*d], 'inside_rank1':[a*a,a*b,a*c,b*b+c*d]}

def main():
 records=[]
 for name,qs in CASES.items():
  Z=list(map(tensor_quad,qs))+K;pairs=list(combinations(range(4),2))+[(j,4+k) for j in range(4) for k in range(6)]+[(4+i,4+j) for i,j in combinations(range(6),2)]
  basis=s.Matrix.hstack(*[s.kronecker_product(Z[i],Z[j])-s.kronecker_product(Z[j],Z[i]) for i,j in pairs]);M=s.Matrix.hstack(*[cyclic(basis[:,j],s.I) for j in range(45)]);ns=M.nullspace();N=s.Matrix.hstack(*ns)
  expected=7 if name in ['outside0','inside_rank1'] else 4;assert len(ns)==expected and N[:6,:].rank()==(6 if expected==7 else 3)
  assert (M*N).applyfunc(s.expand)==s.zeros(256,expected)
  ps=s.symbols('t:'+str(expected));co=(N*s.Matrix(ps)).applyfunc(s.expand);B=s.zeros(10)
  for t,(i,j) in zip(co,pairs):B[i,j]=t;B[j,i]=-t
  if expected==4:assert B[3,:]==s.zeros(1,10)
  # The plane conic is smooth, and the inside marked restriction has the stated rank.
  conic=s.Poly(qs[3].subs(a,0),b,c,d).as_expr();H=s.hessian(conic,[b,c,d]);assert H.det()!=0
  if name.startswith('inside'):assert H[:2,:2].rank()==(2 if name.endswith('2') else 1)
  records.append({'case':name,'quadrics':list(map(str,qs)),'cyclic_kernel_dimension':expected,'SS_projection_dimension':N[:6,:].rank(), 'kernel':[list(map(str,n)) for n in ns],'coefficient_matrix':[[str(v) for v in row] for row in B.tolist()], 'excluded_by_zero_fourth_row':expected==4})
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched',
 'scope':'Every scalar +/-i c=2 projection either vanishes on a line or is one of the two surviving smooth-conic projection candidates.',
 'all_four_conic_projection_kernels':records,
 'geometric_arguments_in_manuscript':['A primitive four-space restricts injectively to a general plane.','Three distinct points impose three independent quadratic conditions, so the reduced base curve has degree at most2.','An integral degree2 curve lies in a plane.','All four conic projections are classified by the intrinsic plane and marked three-space.'],
 'limitations':['The two seven-dimensional kernels are candidates; full rank-six loci, regularity and coefficient orbits are not settled here.','The line-containing four-spaces, other global strata, independent audit and novelty remain open.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all four conic projection kernels, dimensions7/4/4/7, exact zero-row exclusions of two types; written line-or-conic exhaustion')
if __name__=='__main__':main()
