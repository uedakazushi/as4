"""Universal cubic syzygy, support bounds, and c=2 height-two reduction."""
from pathlib import Path
from itertools import combinations
import json,sympy as s
from verify_scalar_large_commutators import S,K
from verify_cy_three_commutators_reduction import Y
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_syzygy_curve_reduction'

def main():
 X=s.Matrix(Y);d=6;qc=s.symbols('q:60');oc=s.symbols('o:36');ac=s.symbols('a:15')
 Q=[sum((qc[10*j+k]*s.Matrix(4,4,list(S[k])) for k in range(10)),s.zeros(4)) for j in range(d)]
 O=[sum((oc[6*j+k]*s.Matrix(4,4,list(K[k])) for k in range(6)),s.zeros(4)) for j in range(d)]
 A=s.zeros(d)
 for t,(j,k) in zip(ac,combinations(range(d),2)):A[j,k]=t;A[k,j]=-t
 q=[(X.T*M*X)[0] for M in Q]
 D=[O[j]-s.I*sum((A[j,k]*Q[k] for k in range(d)),s.zeros(4)) for j in range(d)]
 av=sum((A[j,k]*(q[k]*Q[j]*X-q[j]*Q[k]*X) for j,k in combinations(range(d),2)),s.zeros(4,1))
 ov=sum((q[j]*O[j]*X for j in range(d)),s.zeros(4,1));L=sum((q[j]*D[j]*X for j in range(d)),s.zeros(4,1))
 assert (-av-ov-s.I*(av-ov)+(1-s.I)*L).applyfunc(s.expand)==s.zeros(4,1)
 for j in range(d):assert ((D[j]+D[j].T)/2+s.I*sum((A[j,k]*Q[k] for k in range(d)),s.zeros(4))).applyfunc(s.expand)==s.zeros(4)
 # All constant subspaces W are equivalent; for each dimension check the complete skew system.
 skew_dimensions=[]
 for m in range(5):
  coeff=s.symbols('k:6');T=sum((coeff[k]*s.Matrix(4,4,list(K[k])) for k in range(6)),s.zeros(4))
  rows=list(T[m:,:]);E,_=s.linear_eq_to_matrix(rows,coeff);dim=6-E.rank();assert dim==m*(m-1)//2
  # Symmetrizing a matrix with image in W leaves its bottom-right block zero.
  zz=s.symbols('u:'+str(4*m));B=s.zeros(4)
  for i in range(m):
   for j in range(4):B[i,j]=zz[4*i+j]
  assert ((B+B.T)/2)[m:,m:]==s.zeros(4-m)
  skew_dimensions.append({'W_dimension':m,'skew_image_in_W_dimension':dim})
 # The universal 3x3 minor used to classify linear spaces of reducible quadrics.
 t,aa,bb,cc,ll,mm,rr=s.symbols('t A B C L M R')
 P=s.Matrix([[t*aa,(1+t*bb)/2,t*ll/2],[(1+t*bb)/2,t*cc,t*mm/2],[t*ll/2,t*mm/2,t*rr]])
 det=s.expand(P.det());assert det.coeff(t,1)==-rr/4
 assert s.expand(det.subs(rr,0)-t*t*ll*mm/4-t**3*(bb*ll*mm-aa*mm*mm-cc*ll*ll)/4)==0
 table=[]
 for dimU,rankA,expected in [(4,2,3),(4,4,2),(5,2,3),(5,4,2),(6,2,4),(6,4,3),(6,6,2)]:
  minimum=next(m for m in range(2,5) if dimU-rankA<=m*(m-1)//2);assert minimum==expected
  table.append({'U_dimension':dimU,'SS_rank':rankA,'minimum_contraction_syzygy_rank':minimum})
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched',
 'scope':'Necessary syzygy-support bounds for scalar +/-i; every c=2 primitive symmetric projection has ideal height exactly2.',
 'universal_six_quadric_contraction':'sum_j q_j*(O_j-i*sum_k A_jk Q_k)*X=0',
 'skew_support_dimensions':skew_dimensions,'rank_two_pencil_minor':str(det),'minimum_ranks':table,
 'written_arguments':['Four independent quadrics of height>=3 have at most two independent linear syzygies.','Choose a regular three-quadric subspace and a regular linear reduction in which the fourth quadric survives; use perfect 1x2 pairing in the Artinian quadratic complete intersection.','Existence of that reduction follows from the classification of linear spaces of reducible quadrics and the finite two-factor incidence.','Cubic contraction support and the radical injection exclude height>=3 for c=2.'],
 'limitations':['This is a necessary curve reduction, not a list of all height-two four-quadric spaces or a regularity test.','Other scalar strata, independent audit and novelty remain open.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n');print('PASS: universal six-quadric contraction, all skew support dimensions, reducible-pencil determinant and all remaining rank bounds; written c=2 height-two proof')
if __name__=='__main__':main()
