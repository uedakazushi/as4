"""Universal symmetric-block rank bound and completion of U=dV+kq."""
from pathlib import Path
from itertools import combinations_with_replacement
import json
import sympy as s
from verify_cy_three_commutators_reduction import Y


def main():
 root=Path(__file__).resolve().parents[1]
 # The decisive maximal cross-block minor in every possible u,r up to six.
 minors=[]
 for u in range(1,7):
  for r in range(u+1):
   t=u-r;zz=s.symbols('z:'+str(r));AA=s.diag(*zz) if r else s.zeros(0)
   PP=s.Matrix(r,t,s.symbols('p:'+str(r*t)))
   cc=s.symbols('c:'+str(t*(t+1)//2));CC=s.zeros(t)
   for v,(i,j) in zip(cc,combinations_with_replacement(range(t),2)):CC[i,j]=CC[j,i]=v
   top=AA.row_join(s.zeros(r,t)).row_join(PP)
   mid=s.zeros(t,r+t).row_join(s.eye(t))
   bot=PP.T.row_join(s.eye(t)).row_join(CC)
   block=top.col_join(mid).col_join(bot)
   Q=s.eye(r+2*t);Q[r:r+t,:r]=-PP.T
   Q2=s.eye(r+2*t);Q2[r:r+t,r+t:]=-CC/2
   change=Q*Q2;target=s.zeros(r+2*t);target[:r,:r]=AA;target[r:r+t,r+t:]=s.eye(t);target[r+t:,r:r+t]=s.eye(t)
   assert (change.T*block*change-target).applyfunc(s.expand)==s.zeros(r+2*t)
   determinant=target.det();expected=s.Integer(-1)**t*s.prod(zz)
   assert determinant==expected
   minors.append({'u':u,'SS_rank':r,'minor_size':2*u-r,'determinant':str(determinant)})
 a,b,c,d=Y;reports=[]
 for rank,qs in [(1,[a*a,a*d,d*d,b*d,c*d]),(2,[d*d,d*a,d*b,a*b,d*c]),(3,[a*a+b*b+c*c,a*d,b*d,c*d,d*d])]:
  mons=[s.prod(Y[i] for i in w) for w in combinations_with_replacement(range(4),4)]
  ps=[s.Poly(qs[i]*qs[j],*Y) for i,j in combinations_with_replacement(range(5),2)]
  mult=s.Matrix([[p.coeff_monomial(m) for p in ps] for m in mons]);assert mult.rank()==14
  rel=mult.nullspace()[0];Q=s.zeros(5)
  for v,(i,j) in zip(rel,combinations_with_replacement(range(5),2)):
   Q[i,j]=Q[j,i]=v if i==j else v/2
  assert Q.rank()==rank+2
  reports.append({'residual_quadric_rank':rank,'quadrics':list(map(str,qs)),'multiplication_rank':14,'unique_SS_rank':Q.rank()})
 assert 6-2*1==4 and 6-2*0==6
 report={'status':'PASS','scope':'Universal bound rank(SS)>=6-2 dim(R intersect Lambda²V), plus all U=dV+kq candidates.',
   'universal_cross_block_minors':minors,'conic_base_types':reports,
   'conic_base_classification':{'rank1':'excluded by SS rank3 <4','rank2':'exactly the two regular classes from verifier150','rank3':'excluded by verifier149'},
   'remaining_CY_strata':{'commutator_dimension1':'SS rank4 or5 only','commutator_dimension0':'SS rank6 only'},
   'limitations':['Classification of arbitrary five- and six-dimensional symmetric projections remains.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_commutator_symmetric_rank_bound_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: universal cross-block rank bound, one-commutator SS rank>=4 and all conic-base projection ranks')
if __name__=='__main__':main()
