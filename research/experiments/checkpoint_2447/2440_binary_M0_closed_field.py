import sympy as s,json,time
from pathlib import Path
start=time.monotonic();K=s.QQ.algebraic_field(s.I,s.sqrt(2),s.sqrt(5));ii=K.from_sympy(s.I);tt=K.from_sympy((s.sqrt(10)+s.I*s.sqrt(2))/2);T=tt*tt;eta0=K.from_sympy(s.sqrt(10)*(5-7*s.I*s.sqrt(5))/10);assert eta0*eta0==(T-4)*(4*T-7);results=[];x=s.Symbol('x')
for sign in [1,-1]:
 eta=sign*eta0;A=T*T-25*T+36;B=T*T-23*T+40;mu=(-tt*B+6*eta)/(4*A);S=(T-4)*(T*T-8*T+10+4*tt*(T-8)*mu)/(2*A);fac=s.Poly(x*x-K.to_sympy(S),x,domain=K).factor_list();print('M0_R_SQUARE_FACTOR',sign,str(K.to_sympy(S)),[(str(q.as_expr()),e)for q,e in fac[1]],'SECONDS',time.monotonic()-start,flush=True);results.append({'eta_sign':sign,'S':str(K.to_sympy(S)),'factors':[(str(q.as_expr()),e)for q,e in fac[1]]})
Path('work/2440_binary_M0_closed_field.json').write_text(json.dumps({'field':'QQ(i,sqrt2,sqrt5)','cases':results,'seconds':time.monotonic()-start},indent=2)+'\n')
