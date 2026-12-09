"""Exclude the entire r=1 boundary of the full-shared P family in degree five.
All lambda !=0,-1 and both signs; independent audit and global coverage open.
"""
from pathlib import Path
import json
import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_full_shared_invertible_reduction import normal,SHARED
from verify_cy_zero_commutators_four_simple_inactive_shared_vertex_excluded import isunit
from exact_multivariate_hilbert import hilbert
from exact_gaussian_hilbert import GaussianField

def main():
 lam,x,g,U,Km,A,B,C,J,D,R=setup();a=2*lam**2+2*lam+1;b=2*lam+1;normals={}
 for eta in [-1,1]:
  vv=normal(lam,s.S.One,x,g,eta);assert set(vv)>={g,*x}
  assert all(isunit(s.together(v).as_numer_denom()[1],[lam,lam+1]) for v in vv.values())
  assert all(s.cancel(e.subs(vv,simultaneous=True))==0 for e in D)
  BB=B.subs(vv,simultaneous=True).applyfunc(s.cancel)
  stars=[[0,1,2],[0,3,4],[1,3,5],[2,4,5]]
  assert all(s.cancel(BB[I,I].det())==0 for I in stars)
  from itertools import combinations
  for I in stars[:2]:
   M=BB[I,I];assert M[0,0]==1
   assert all(s.cancel(M[list(rr),list(cc)].det())==0 for rr in combinations(range(3),2) for cc in combinations(range(3),2))
  prod=s.factor(s.prod(vv[x[i]] for i in SHARED));assert isunit(prod,[lam,lam+1,a,b]);assert s.cancel(vv[x[7]]/b)!=0 and s.cancel(vv[x[16]]/a)!=0
  normals[str(eta)]={str(k):str(v) for k,v in vv.items()}
 vv=normal(lam,s.S.One,x,g,1);RR=R.subs(vv,simultaneous=True).applyfunc(s.cancel)
 assert all(isunit(s.together(v).as_numer_denom()[1],[lam,lam+1]) for v in RR)
 K=GaussianField((lam,));relations=[[(i//4,i%4,K.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]!=0] for j in range(6)]
 dims,ranks=hilbert(relations,K,5);assert dims==[1,4,10,20,35,58]
 negative=R.subs(normal(lam,s.S.One,x,g,-1),simultaneous=True)
 assert all(s.cancel(s.conjugate(v).subs(s.conjugate(lam),lam)-w)==0 for v,w in zip(RR,negative))
 out={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Entire P_eta(lambda,r=1), lambda !=0,-1, eta=+-1; includes zero-shared specializations','normal_coefficients':normals,'full_shared_domain':str(lam*(lam+1)*a*b)+' !=0','all_vertex_principal_determinants_zero':True,'first_two_vertex_blocks_rank_one':True,'universal_denominator_units':['lambda','lambda+1'],'generic_exact_hilbert':dims,'native_exact_rank_certificates':ranks,'degree_five_full_word_matrix_rank':4**5-58,'specialization_argument':'The degree-five relation-span matrix has entries in QQ(i)[lambda,1/(lambda*(lambda+1))]. Generic rank966 bounds every specialization rank above by966, so every degree-five dimension is at least58>56. Negative sign is coefficient conjugacy.','conclusion':'No member has Hilbert series (1-t)^(-4), hence no member belongs to the classification target.','limitations':['This excludes this explicit boundary family, not yet every rank-one or every all-vertex-singular candidate.','Invertible P family all algebraic regularity, T specializations, remaining geometric strata, independent audit and global classification remain open.']}
 (Path(__file__).resolve().parents[1]/'certificates/cy_zero_commutators_four_simple_full_shared_boundary_excluded_certificate.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
 print('PASS: full P r=1 boundary excluded at every parameter by dim A5>=58>56')

if __name__=='__main__':main()
