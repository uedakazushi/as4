from pathlib import Path
import json,time,sympy as S
st=time.monotonic();data=json.load(open('work/5193_Sunit_original_setup.json'));A,H,C,D,f,j,p,w,x,y=S.symbols('A H C D f j p w x y');xx=1/H+y*H-H**2;subs={A:2*H*(y-2*H-C),D:-H*C,w:H*y*y-4*H**3-2*H*(H+y)*C-3,j:f/H**2,p:2*f/H,x:xx}
Q=[S.factor(S.sympify(q.replace('^','**')).subs(subs,simultaneous=True))for q in data['sources'][:15]];P=S.factor(S.sympify(data['P'].replace('^','**')).subs(subs,simultaneous=True));GG=S.factor((8*x**3-x*x*y*y-70*x*y+8*y**3+343).subs(x,xx)*H**3)
for i,q in enumerate(Q):print(i,q,flush=True)
print('P',P,'GAMMA',GG,'SECONDS',time.monotonic()-st,flush=True)
Path('work/5214_Sunit_Laurent_model_equations.json').write_text(json.dumps({'Q':[str(q)for q in Q],'P':str(P),'Gamma':str(GG),'seconds':time.monotonic()-st},indent=2)+'\n')
