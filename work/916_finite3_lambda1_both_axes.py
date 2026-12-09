from pathlib import Path
import sympy as s
v=s.symbols('v:15');h=s.Symbol('h');names={str(x):x for x in (*v,h)}
text=Path('work/907_finite3_simple3_lambda1_v12one_basis.txt').read_text();polys=[s.sympify(pp.replace('^','**'),locals=names).subs(v[14],1)for pp in text.strip().split(',')if pp.strip()and'h'not in pp]
u,y,t,n=s.symbols('u y t n');B=y-u;m=t*(2*u*B-1)/2;x=B-2*m
su={v[2]:u,v[4]:t,v[7]:m,v[8]:x,v[9]:t,v[13]:n}
P=[s.expand(pp.subs(su,simultaneous=True))for pp in polys];G=s.groebner(P,n,t,y,u);print('GB',len(G.polys),flush=True)
for pp in G.polys:print(s.factor(pp.as_expr()),flush=True)
