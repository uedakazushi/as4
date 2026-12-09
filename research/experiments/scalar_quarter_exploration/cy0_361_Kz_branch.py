import json,sympy as s,sys
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K
a,b,c,d=Y;r=json.load(open('work/361_D1_sq_Kz_pf.json'));v=s.symbols('xi:7');p,q,h=s.symbols('p q h');C=s.Matrix(r['Cr']).subs({v[6]:1,v[3]:0,v[4]:0,v[1]:p,v[2]:q,v[5]:h,v[0]:-p*h},simultaneous=True).applyfunc(s.expand);Z=s.Matrix.hstack(*[tensor_quad(s.sympify(f))for f in r['U']],*K);F=(Z*s.diag(*([1]*5+[s.I]*6))*C).applyfunc(s.expand)
for j in range(11):
 print('F',j,[(i,s.factor(F[i,j]))for i in range(16)if F[i,j]!=0],flush=True)
for name,vec in [('a²',tensor_quad(a*a)),('c²',tensor_quad(c*c)),('d²',tensor_quad(d*d))]:print('TARGET',name,'augmentedrank',F.row_join(vec).rank(),'rank',F.rank(),flush=True)
