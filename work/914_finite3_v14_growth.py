import sys,json
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
D=build_model();v=D['symbols'];m,z=s.symbols('m z');reports=[]
for eps in (1,-1):
 x=eps*2*s.I;u=s.expand((m*x-2*m-x-2)/2)
 den=s.expand(2*u*m-2*u-4*m-2*x);w=s.cancel(m/den)
 print(eps,'u',u,'w',s.factor(w),'den',s.factor(den),flush=True)
 vals={1:-s.Rational(1,2),2:u,3:z,5:2,7:m,8:x,9:w,13:1,14:1}
 CC=D['matrix'].subs({a:vals.get(j,0)for j,a in enumerate(v)}).applyfunc(s.cancel);SS=CC[:6,:6];assert (CC[6:,6:]*SS.det()-CC[6:,:6]*SS.adjugate()*CC[:6,6:]).applyfunc(s.cancel)==s.zeros(6)
 print('SSDET',s.factor(SS.det()),flush=True)
 R=(D['frame']*CC[:,:6]).applyfunc(s.cancel);M=s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R));rank=DomainMatrix.from_Matrix(M).convert_to(s.QQ_I.frac_field(m,z)).rank();print('RANK',rank,flush=True);reports.append({'eps':eps,'u':str(u),'w':str(w),'rank':rank})
open('work/914_finite3_v14_growth_report.json','w').write(json.dumps(reports,indent=2)+'\n')
