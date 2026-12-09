from pathlib import Path
import json,sympy as S
from sympy.polys.fields import field
from sympy import QQ
K,u,d,w=field('u,d,w',QQ);c=u-d-1;rho=4*c-d*d;L=2*c-d*(w-2);G=8*c*(c-d)*(w-4)-L*L;Sig=L*L+8*c*(d-4)*(w-4);Pi=4*c*c*(w-3)-4*c*d*(3*w-10)-8*c*(w-2)*(w-4)+d*d*(3*w*w-12*w+4);expected=[-w*w*rho*rho*Sig/((w-4)**2*G),-4*w*w*L*rho*rho/((w-4)*G),2*w*rho*Pi/((w-4)*G),4*w*L*rho/G,K(1)];D=json.load(open('work/3671_explicit_quartic_report.json'))
for a,b in zip(expected,D['monic_quartic_coefficients_ascending']):assert a==K.from_expr(S.sympify(b))
print('COMPACT_QUARTIC_COEFFICIENTS_EXACT_MATCH',flush=True)
Path('work/3673_compact_quartic.json').write_text(json.dumps({'c':'u-d-1','rho':'4*c-d^2','L':'2*c-d*(w-2)','Gamma':'8*c*(c-d)*(w-4)-L^2','Sigma':'L^2+8*c*(d-4)*(w-4)','Pi':'4*c^2*(w-3)-4*c*d*(3*w-10)-8*c*(w-2)*(w-4)+d^2*(3*w^2-12*w+4)','polynomial':'Gamma*(w-4)^2*l^4+4*w*L*rho*(w-4)^2*l^3+2*w*rho*Pi*(w-4)*l^2-4*w^2*L*rho^2*(w-4)*l-w^2*rho^2*Sigma','status':'EXACT_MATCH_FRESH_ELIMINANT'},indent=2)+'\n')
