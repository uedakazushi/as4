from pathlib import Path
import sympy as s
v=s.symbols('v:15');h=s.Symbol('h');data=s.sympify('['+Path('work/1076_simple_remaining_modular_scan/simple3_lambda2_v0one_basis.txt').read_text().strip().replace('^','**')+']',locals={str(x):x for x in(*v,h)})
for q in data:
 P=s.Poly(q,*v,h,modulus=1009)
 if P.total_degree()<=3:print(P.as_expr())
