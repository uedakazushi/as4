import json,sympy as s,sys
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
for name in ['x1_one','x1_two','x0_zero_one']:
 rec=json.load(open('work/312_'+name+'_pf.json'));n=len(rec['N']);u=s.symbols('u:'+str(n));Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in rec['U']],*K);D=s.diag(*([1]*5+[s.I]*6));F0=(Z*D*s.Matrix(rec['Cr'])*D).applyfunc(s.expand)
 if name=='x1_one':subs=[{u[6]:0,u[3]:u[4]/2,u[1]:0,u[2]:sgn*s.I*u[4]}for sgn in[1,-1]];vs=[u[0],u[4],u[5]]
 elif name=='x1_two':
  # 2 z^2+4 zh+2 h^2+2 h^2? parameterize homogeneous conic by solving for u3 over QQ(i).
  # Equation: 2(u3+u5+u6)^2+2u5^2-u6^2.
  # Leave the quadratic relation for subsequent analysis; sample exact rational point u3=u6=0,u5=0 disallowed H.
  continue
 else:subs=[{u[6]:0,u[3]:0,u[1]:0,u[8]:0,u[7]:0,u[4]:0}];vs=[u[0],u[2],u[5],u[9]]
 for ix,sub in enumerate(subs):
  F=F0.subs(sub,simultaneous=True).applyfunc(s.expand);dom=s.QQ_I.frac_field(*vs);T=s.kronecker_product(s.eye(4),F).row_join(s.kronecker_product(F,s.eye(4)));rank=len(DomainMatrix.from_Matrix(T).convert_to(dom).rref()[1]);print(name,ix,'A3',64-rank,'H',[s.factor(s.sympify(h).subs(sub,simultaneous=True))for h in rec['H']],flush=True)
