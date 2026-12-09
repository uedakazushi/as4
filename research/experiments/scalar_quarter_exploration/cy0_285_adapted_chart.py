import sympy as s,json,itertools,time
from pathlib import Path
x,y=s.symbols('x y');t=s.symbols('t:7');a,b,c,d,p,q,r=s.symbols('a b c d p q r');u=[a,b,c,d,p,q,r];src=json.load(open('work/285_six_polynomial_chart.json'));sub=dict(zip(t,[a,b,p,(q-b)/y,c,d,(c-r)/y]));C=s.Matrix(src['C']).subs(sub,simultaneous=True).applyfunc(s.cancel)
h=[s.factor((s.sympify(H)/s.sympify(cont)).subs(sub,simultaneous=True)) for H,cont in zip(src['H'],src['H_contents'])]
for j,H in enumerate(h):print(j,H,flush=True)
Path('work/285_adapted_chart.json').write_text(json.dumps({'variables':list(map(str,u)),'substitution':{str(k):str(v) for k,v in sub.items()},'C':C.tolist(),'H':list(map(str,h))},indent=2,default=str)+'\n')
