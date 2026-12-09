import sys;sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
x=s.Symbol('x');K=s.QQ_I.frac_field(x)
for name in('double3_lambda100','double3_lambda101'):
 D=build_model(True,name);sv=D['symbols'];cases=[]
 if name.endswith('100'):
  print('TORUS',s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in(1,2,3)]).det(),s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in(1,8,3)]).det(),flush=True)
  for sig in(1,-1):
   for ep in(0,1):
    cases.append(('v8zero_'+str(sig)+'_'+str(ep),{1:1,2:1,3:ep,4:-2*sig,5:-2,9:2*sig,12:-2,13:sig}))
    cases.append(('v8one_'+str(sig)+'_'+str(ep),{1:1,2:x,3:ep,4:-sig*(x-2),5:x*(x-2),7:-sig*x/2,8:1,9:sig*(x-2),12:-2,13:sig*(x-2)/2}))
 else:
  for sig in(1,-1):
   cases.append(('v2zero_'+str(sig),{1:1,3:-sig,4:2,5:1,7:-2*sig,8:-4,12:-2,13:sig}))
   cases.append(('v2one_'+str(sig),{1:1,2:1,3:-sig,4:-s.Rational(4,3),5:-s.Rational(2,3),7:-2*sig/s.Integer(3),8:s.Rational(8,9),10:2*sig/s.Integer(3),11:sig/s.Integer(3),12:-2,13:sig/s.Integer(3)}))
 for label,values in cases:
  C=D['matrix'].subs({var:values.get(j,0)for j,var in enumerate(sv)}).applyfunc(s.expand);S=C[:6,:6];print(name,label,'SS',s.factor(S.det()),flush=True);assert S.det()!=0 and(C[6:,6:]-C[6:,:6]*S.inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);R=(D['frame']*C[:,:6]).applyfunc(s.expand);M=DomainMatrix.from_Matrix(s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R)).T).convert_to(K);E,piv=M.rref();rank=len(piv);assert(M-M.extract(list(range(48)),list(piv))*E.extract(list(range(rank)),list(range(64)))).is_zero_matrix;print(name,label,'RANK',rank,'A3',64-rank,flush=True)
