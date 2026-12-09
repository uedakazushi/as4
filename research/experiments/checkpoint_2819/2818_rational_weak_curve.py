from pathlib import Path
import json,sympy as s
v=s.Symbol('s',real=True);x,p,q=s.symbols('x p q',real=True);xx=(v**4+2*v*v+5)/(4*v);qq=(v*v+1)/(2*v);f=5*q**4-2*x*q**3-2*q*q-2*x*q+x*x+1;assert s.cancel(f.subs({x:xx,q:qq}))==0
pp=s.factor(-(10*qq**3+xx*qq**2+(xx**2-6)*qq-xx**2-5*xx+4)/(xx**2-4));print('EXACT_WEAK_RATIONAL_PARAMETERS','x',xx,'q',qq,'p',pp,flush=True)
data=json.loads(Path('work/2817_weak_plane_family.json').read_text());uv=[s.factor(s.sympify(c,locals={'x':x,'p':p,'q':q}).subs({x:xx,p:pp,q:qq}))for c in data['compact_u']];P=s.factor(s.sympify(data['original_P'],locals={'x':x,'p':p,'q':q}).subs({x:xx,p:pp,q:qq}));print('ORIGINAL_WEAK_P',P,flush=True)
for pfi in data['original_border_Pfaffians']:assert s.cancel(s.sympify(pfi,locals={'x':x,'p':p,'q':q}).subs({x:xx,p:pp,q:qq}))==0
out={'status':'EXACT_ORIGINAL_RATIONAL_WEAK_CURVE_CANDIDATES_NOT_GROWTH_PROOF_YET','x':str(xx),'y':'1','p':str(pp),'q':str(qq),'u':list(map(str,uv)),'P':str(P),'scope':'Explicit rational candidate curve; full original line coverage and generic/closed growth exclusion not yet established.'};Path('work/2818_rational_weak_curve.json').write_text(json.dumps(out,indent=2)+'\n');print('EXACT_RATIONAL_WEAK_CURVE_ORIGINAL_PF_IDENTITIES_PASS',flush=True)
