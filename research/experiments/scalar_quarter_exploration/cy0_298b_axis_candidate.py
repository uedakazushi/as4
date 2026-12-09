import json,sympy as s,sys
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
r=json.load(open('work/296_conic_pf.json'))[2];C=s.Matrix(r['C']);u=s.symbols('u:14');D=s.diag(*([1]*5+[s.I]*6));a,b,c,d=Y;Zs=s.Matrix.hstack(*map(tensor_quad,[a*a,a*b,a*c,a*d,b*b]));Km=s.Matrix.hstack(*K);Z=Zs.row_join(Km);z,t,h=s.symbols('z t h');sub=dict.fromkeys(u,0)|{u[0]:t,u[9]:1,u[13]:h,u[6]:z*h};Cn=C.subs(sub,simultaneous=True);F=Z*D*Cn*D;print('MODEL_ROWS',F.T.rref()[0][:6,:]);print('PF_FACTORS',set(str(s.factor(s.sympify(p).subs(sub,simultaneous=True)))for p in r['pfaffians']));print('H',[s.factor(s.sympify(p).subs(sub,simultaneous=True))for p in r['H']]);print('C',Cn)
