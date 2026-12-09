import sympy as s,json,time
from pathlib import Path
start=time.monotonic();K=s.QQ.algebraic_field(s.I,s.sqrt(209),s.sqrt(86));ii=K.from_sympy(s.I);tt=K.from_sympy((3*s.sqrt(209)+2*s.I*s.sqrt(86))/25);T=tt*tt;assert 625*T*T-3074*T+7921==K.zero;x=s.Symbol('x');Delta=(T-4)*(4*T-7);fac=s.Poly(x*x-K.to_sympy(Delta),x,domain=K).factor_list();print('K0_ETA_SQUARE_FACTOR',str(K.to_sympy(Delta)),[(str(q.as_expr()),e)for q,e in fac[1]],'SECONDS',time.monotonic()-start,flush=True)
report={'scope':'Characteristiczero exactfield factorization only, no candidatecover or AS claim','basefield':'QQ(i,sqrt209,sqrt86), degree8','T':str(K.to_sympy(T)),'Delta':str(K.to_sympy(Delta)),'eta_factors':[(str(q.as_expr()),e)for q,e in fac[1]],'r_cases':[]}
for q,e in fac[1]:
 if q.degree()!=1:continue
 eta=-q.rep.to_list()[1]/q.rep.to_list()[0]
 for sign in [1,-1]:
  ee=sign*eta;A=T*T-25*T+36;B=T*T-23*T+40;mu=(-tt*B+6*ee)/(4*A);S=(T-4)*(T*T-8*T+10+4*tt*(T-8)*mu)/(2*A);rf=s.Poly(x*x-K.to_sympy(S),x,domain=K).factor_list();print('K0_R_SQUARE_FACTOR',sign,str(K.to_sympy(S)),[(str(z.as_expr()),e)for z,e in rf[1]],'SECONDS',time.monotonic()-start,flush=True);report['r_cases'].append({'eta':str(K.to_sympy(ee)),'S':str(K.to_sympy(S)),'r_factors':[(str(z.as_expr()),e)for z,e in rf[1]]})
report['seconds']=time.monotonic()-start;Path('work/2456_binary_K0_closed_field.json').write_text(json.dumps(report,indent=2)+'\n')
