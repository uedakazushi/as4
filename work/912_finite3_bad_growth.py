import sys,json
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
D=build_model();v=D['symbols'];m,x,z=s.symbols('m x z');Z=D['frame'];C=D['matrix'];reports=[]
for kind in ('v11','core'):
 for eps in (1,-1):
  if kind=='v11':
   mm=eps*s.I;vals={2:((mm-1)*x-2*(mm+1))/2,5:2,7:mm,8:x,11:z,13:1};params=(x,z)
  else:
   xx=eps*2*s.I;vals={2:(m*xx-2*m-xx-2)/2,3:z,5:2,7:m,8:xx,13:1};params=(m,z)
  CC=C.subs({a:vals.get(j,0)for j,a in enumerate(v)});SS=CC[:6,:6];print(kind,eps,'P',s.factor(D['pfaffian'].as_expr().subs({a:vals.get(j,0)for j,a in enumerate(v)})),flush=True)
  assert (CC[6:,6:]*SS.det()-CC[6:,:6]*SS.adjugate()*CC[:6,6:]).applyfunc(s.expand)==s.zeros(6)
  R=(Z*CC[:,:6]).applyfunc(s.expand);M=s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R));K=s.QQ_I.frac_field(*params);DM=DomainMatrix.from_Matrix(M).convert_to(K);rank=DM.rank();print(kind,eps,'CUBIC_RANK',rank,flush=True);reports.append({'kind':kind,'eps':eps,'generic_rank':rank,'uniform_upper_rank':rank,'full_parameters':list(map(str,params))})
open('work/912_finite3_bad_growth_report.json','w').write(json.dumps(reports,indent=2)+'\n')
