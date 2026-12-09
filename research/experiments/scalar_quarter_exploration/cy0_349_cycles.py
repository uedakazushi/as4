import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;t,p,q=s.symbols('t p0 q')
specs=[('W3_cd',c+d,-a+c-d,8),('W3_ad',a+d,a-d,5),('WS_ac',a+c,a-c,5),('W21_ct',c+t*d,c-t*d,8),('W21_act',a+c+t*d,(t+1)*a+(t-1)*c+t*(1-t)*d,5),('WG_apcq',a+p*c+q*d,p*q*a+q*c+p*d,5),('W21_ct_m1',c-d,c+d,8),('W21_act_0',a+c,a-c,5),('W21_act_1',a+c+d,2*a,5),('W21_act_m1',a+c-d,-2*c-2*d,5),('WG_apc',a+p*c,d,5)]
for name,ell,emm,col in specs:
 path=Path('work/349_'+name+'_full.json')
 if not path.exists():continue
 j=json.loads(path.read_text());
 if all(v=='0'for v in j['H']):continue
 Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in j['U']],*K);F=(Z*s.diag(*([1]*5+[s.I]*6))*s.Matrix(j['C'])).applyfunc(s.expand);v=s.Matrix([s.Poly(ell,*Y).coeff_monomial(x)for x in Y]);w=s.Matrix([s.Poly(emm,*Y).coeff_monomial(x)for x in Y]);P=s.Matrix.hstack(s.kronecker_product(v,w),s.kronecker_product(w,v));rows=list(P.T.rref()[1]);B=P[rows,:];T=(B.inv()*F[rows,[0,col]]).applyfunc(s.cancel).applyfunc(s.factor);assert(P*T-F[:,[0,col]]).applyfunc(s.cancel)==s.zeros(16,2)
 print(name,'PAIR',col,'COEFF',T.tolist(),'DET',s.factor(T.det()),flush=True)
 out={'ell':str(ell),'m':str(emm),'columns':[0,col],'coefficient_matrix':[[str(v)for v in row]for row in T.tolist()]};Path('work/349_'+name+'_cycle.json').write_text(json.dumps(out,indent=2)+'\n')
