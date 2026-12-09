"""Exclude the paw marked four-point projection on both irreducible rank loci."""
from pathlib import Path
from itertools import combinations
import json,sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_scalar_quarter_three_commutators_complete import pf
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_paw_excluded'
t=s.symbols('t:7');t0,t1,t2,t3,t4,t5,t6=t

def main():
 source=json.loads((ROOT/'certificates/scalar_quarter_four_point_projection_kernels_certificate.json').read_text());assert source['status']=='PASS'
 B=s.Matrix(next(r['B']for r in source['all10_support_charts']if r['case']=='paw'));pp=[s.factor(pf(B.extract(ix,ix)))for ix in combinations(range(11),8)];G=s.groebner([p for p in pp if p],*t,extension=s.I);assert len(G)==74
 # This forces either (t4,t5)=0 or (t0,t3)=0, including their intersection.
 for p in[(t0*t4)**2,(t0*t5)**2,(t3*t4)**2,(t3*t5)**2]:assert G.reduce(p)[1]==0
 F=2*t0*t6+t2*t3-2*t3*t3;E=2*t1*t4-2*t1*t5+t2*t5-2*t5*t5
 cases=[('X',{t4:0,t5:0},F,t0,t6,t3*(2*t3-t2)/(2*t0)),('Y',{t0:0,t3:0},E,t1,t4,t5*(2*t1-t2+2*t5)/(2*t1))];out=[]
 for name,zero,Q,pivot,solved,value in cases:
  vv=[x for x in t if x not in zero];GG=s.groebner([s.expand(p.subs(zero))for p in G],*vv,extension=s.I);assert GG.reduce(s.expand(Q*Q))[1]==0
  # Each substituted original Pfaffian is divisible by Q, so V(Pf8) is exactly V(Q) set-theoretically in this component.
  assert all(s.rem(s.Poly(s.expand(p.subs(zero)),*vv,extension=s.I),s.Poly(Q,*vv,extension=s.I)).is_zero for p in pp)
  Hess=s.hessian(Q,vv);assert Hess.rank()==4
  minor=None
  for ix in combinations(range(len(vv)),4):
   det=s.factor(Hess.extract(ix,ix).det())
   if det:minor={'indices':ix,'determinant':str(det)};break
  assert minor is not None
  BB=B.subs({**zero,solved:value},simultaneous=True).applyfunc(s.cancel);assert all(not (s.denom(e).free_symbols-{pivot})for e in BB)
  assert s.cancel(Q.subs(solved,value))==0
  field=s.QQ_I.frac_field(*sorted(BB.free_symbols,key=str));D=DomainMatrix.from_Matrix(BB[:5,:]).convert_to(field);rr,piv=D.rref();assert len(piv)==3
  N=D.transpose().nullspace().to_Matrix().T;assert N.shape==(5,2)and (BB[:5,:].T*N).applyfunc(s.cancel)==s.zeros(11,2)
  assert len(DomainMatrix.from_Matrix(N).convert_to(field).rref()[1])==2
  out.append({'component':name,'zero_coordinates':list(map(str,zero)),'irreducible_quadric':str(Q),'pfaffian_ideal_after_substitution':list(map(str,GG)),'quadric_square_in_ideal':True,'all_original_pfaffians_divisible_by_quadric':True,'hessian_rank':4,'nonzero_hessian_4_minor':minor,'dense_open_nonzero_coordinate':str(pivot),'solved_coordinate':str(solved),'solution':str(value),'symmetric_block_generic_rank':3,'rational_row_kernel':[[str(e)for e in row]for row in N.tolist()],'all_specializations_symmetric_rank_at_most':3})
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'All scalar +/-i c1 targets with paw marked four-independent-point projection are excluded.','full_pf8_groebner_basis':list(map(str,G)),'two_exhaustive_irreducible_components':out,'boundary_argument':'Each homogeneous quadric has rank4, hence is irreducible. The chosen nonzero-coordinate open is dense. Polynomial fourth minors vanish on it, hence on the entire irreducible quadric, including all parameter boundaries.','limitations':['Remaining seven marked graph supports, other base schemes, c0 and global strata remain open.','This is an exclusion by actual symmetric rank, not an AS regularity classification of lower-rank projections.','Independent audit and novelty search remain pending.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: all165 Pf8 and74-generator GB; exhaustive product-zero split; two rank4 irreducible quadrics; generic symmetric rank3 extends to every boundary.')
if __name__=='__main__':main()
