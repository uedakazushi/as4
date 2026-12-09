import json,sys,sympy as s
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
x,y=s.symbols('x y');z=s.symbols('z:10');B=s.Matrix(json.load(open('work/284_six_charts.json'))[0]['B11']).subs({x:1,y:2});B=B.subs({z[0]:z[7]+2*z[9],z[1]:z[5]-2*z[9],z[2]:-z[5]-z[7],z[3]:z[9]},simultaneous=True).applyfunc(s.expand);a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c-a*b,a*d-a*b,b*c-a*b,b*d-a*b,c*d-2*a*b]),*K);F=(Z*B).applyfunc(s.expand);T=s.kronecker_product(s.eye(4),F).row_join(s.kronecker_product(F,s.eye(4)));dom=s.QQ_I.frac_field(z[5],z[7],z[9]);print('B rank',len(DomainMatrix.from_Matrix(B).convert_to(dom).rref()[1]),'degree3 rank',len(DomainMatrix.from_Matrix(T).convert_to(dom).rref()[1]),flush=True)
