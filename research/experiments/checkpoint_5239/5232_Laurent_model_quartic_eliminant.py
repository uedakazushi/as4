from pathlib import Path
import json,time,sympy as S
st=time.monotonic();H,y,C,z=S.symbols('H y C z');Q=4*C*C*H**4+(12*H**5-4*H**4*y)*C+10*H**6-7*H**5*y+H**4*y*y+5*H**3-H*H*y+(2*H**4-3*H**3*y+H*H*y*y+H-y)*z
R=8*C*H**4*(H**3-1)+16*H**8-10*H**7*y+H**6*y*y+6*H**5-H*H+(8*H**6-10*H**5*y+3*H**4*y*y+6*H**3-4*H*H*y+1)*z
Csol=S.solve(R,C)[0];el=S.Poly(S.cancel(Q.subs(C,Csol)).as_numer_denom()[0],z);coeff=[S.factor(el.coeff_monomial(z**i))for i in range(3)]
for i,q in enumerate(coeff):print('Q_COEFF',i,q,flush=True)
print('COMMON_COEFFICIENT_GCD',S.factor(S.gcd_list(coeff)),flush=True);print('SECONDS',time.monotonic()-st,flush=True)
Path('work/5232_Laurent_model_quartic_eliminant.json').write_text(json.dumps({'C_solution':str(Csol),'f2_coefficients':[str(q)for q in coeff],'seconds':time.monotonic()-st},indent=2)+'\n')
