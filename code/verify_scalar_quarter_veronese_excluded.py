"""All c=2 scalar-quarter projections containing a binary symmetric square are impossible."""
from pathlib import Path
from itertools import combinations
import json,sympy as s
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_veronese_excluded'
a,b,c,d=Y

def main():
 qs=[a*a,a*b,b*b,a*c+b*d];Z=list(map(tensor_quad,qs))+K;pairs=list(combinations(range(4),2))+[(j,4+k) for j in range(4) for k in range(6)]+[(4+i,4+j) for i,j in combinations(range(6),2)]
 basis=s.Matrix.hstack(*[s.kronecker_product(Z[i],Z[j])-s.kronecker_product(Z[j],Z[i]) for i,j in pairs]);M=s.Matrix.hstack(*[cyclic(basis[:,j],s.I) for j in range(45)]);ns=M.nullspace();assert len(ns)==7;N=s.Matrix.hstack(*ns);assert (M*N).applyfunc(s.expand)==s.zeros(256,7)
 tt=s.symbols('t:7');co=(N*s.Matrix(tt)).applyfunc(s.expand);B=s.zeros(10)
 for t,(i,j) in zip(co,pairs):B[i,j]=t;B[j,i]=-t
 E=[0,1,2,4];F=[3,5,6,7,8];assert B[9,:]==s.zeros(1,10) and B.extract(F,F)==s.zeros(5)
 assert s.Matrix.hstack(*Z).rank()==10
 # The only three-variable alternative has deficient first flattening support.
 Qsmall=s.Matrix.vstack(*[s.hessian(q,Y) for q in [a*a,a*b,b*b,a*c]]);assert Qsmall.rank()==3
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched',
 'scope':'Every scalar Nakayama +/-i c=2 projection U containing Sym²L for a two-space L is excluded.',
 'unique_concise_projection':list(map(str,qs)),'cyclic_kernel_dimension':7,'kernel':[list(map(str,n)) for n in ns],'coefficient_matrix':[[str(v) for v in row] for row in B.tolist()],
 'active_four_block':E,'isotropic_five_block':F,'identically_zero_coordinate':9,
 'uniform_argument':'Rank B=6 forces off-diagonal block rank<=3. Projection of im B away from Sym²L has rank<=4, so im B intersects Sym²L in dimension>=2 and contains a square.',
 'limitations':['Other line-containing c=2 projections, c<=1, other global strata, independent audit and novelty remain open.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n');print('PASS: all7 cyclic parameters, universal isotropic five-block and zero coordinate, unique concise projection; written all-parameter square obstruction')
if __name__=='__main__':main()
