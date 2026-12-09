import json
import sympy as s
r=json.load(open('work/2029_diagonal_zero_unified_restricted.json'));u=s.Symbol('u',real=True);v=s.symbols('v:12');loc={'u':u}|{str(x):x for x in v};P=s.sympify(r['SS'],locals=loc);A,B,C,D,E,F=[v[j] for j in [0,1,5,6,10,11]];tau=s.Symbol('tau',real=True);J=(u+1)*C*C-A*D;K=s.expand(P+2*E*J);print('KFACTOR',s.factor(K),flush=True)
print('KQUADAFTERBF=EC',s.factor(K.subs(E,B*F/C)*C/F),flush=True)
print('C=F=1_K',s.factor(K.subs({C:1,F:1,E:B},simultaneous=True).subs(u,tau-1)),flush=True)
print('A=0_K',s.factor(K.subs({A:0,E:B*F/C},simultaneous=True)),flush=True)
