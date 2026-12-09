from pathlib import Path
import json,sympy as S,time
st=time.monotonic();data=json.load(open('work/5193_Sunit_original_setup.json'));A,H,C,D,f,j,p,w,x,y=S.symbols('A H C D f j p w x y');xx=1/H+y*H-H**2;subs={A:2*H*(y-2*H-C),D:-H*C,w:H*y*y-4*H**3-2*H*(H+y)*C-3,j:f/H**2,p:2*f/H,x:xx};qd=json.load(open('work/5214_Sunit_Laurent_model_equations.json'));Q=S.factor(-S.sympify(qd['Q'][1])*H**3/2);dom=S.QQ.frac_field(H,f,y);res=[]
for i,text in enumerate(data['sources'][15:30]):
 q=S.cancel(S.sympify(text.replace('^','**')).subs(subs,simultaneous=True));rem=S.Poly(q,C,domain=dom).rem(S.Poly(Q,C,domain=dom)).as_expr();rr=S.factor(rem);res.append(str(rr));print('PHI_REMAINDER',i,rr,time.monotonic()-st,flush=True)
Path('work/5225_Laurent_Phi_reduction.json').write_text(json.dumps({'Q':str(Q),'Phi_remainders':res,'seconds':time.monotonic()-st},indent=2)+'\n')
