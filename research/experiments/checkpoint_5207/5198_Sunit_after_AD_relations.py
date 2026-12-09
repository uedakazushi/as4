from pathlib import Path
import json,sympy as S,time
st=time.monotonic();d=json.load(open('work/5193_Sunit_original_setup.json'));A,H,C,D,f,j,p,w,x,y=S.symbols(','.join(d['variables']));sub={A:2*H*(y-2*H-C),D:-H*C,w:H*y*y-4*H**3-2*H*(H+y)*C-3};Q=[S.factor(S.sympify(q.replace('^','**')).subs(sub,simultaneous=True))for q in d['sources'][:15]];P=S.factor(S.sympify(d['P'].replace('^','**')).subs(sub,simultaneous=True));Path('work/5198_Sunit_after_AD_relations.json').write_text(json.dumps({'variables':['H','C','f','j','p','x','y'],'Q':[str(q)for q in Q],'P':str(P)},indent=2)+'\n')
for i,q in enumerate(Q):print(i,q,flush=True)
print('P_FACTOR',P,flush=True);print('SECONDS',time.monotonic()-st)
