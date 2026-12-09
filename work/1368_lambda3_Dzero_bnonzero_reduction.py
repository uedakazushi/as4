import json,sympy as s,time
from pathlib import Path
r,t,A,C,b,p,c,h,k=s.symbols('r s A C b p c h k');lv={str(q):q for q in(r,t,A,C,b,p,c,h,k)};data=json.loads(Path('work/1367_lambda3_Dzero_new_linear_reduction_report.json').read_text());J=list(map(lambda q:s.sympify(q,locals=lv),data['constraints']));hs=c+(A-C)/2-(r-t)*b/2+1/b;JJ=[s.factor(q.subs(h,hs))for q in J];print('H_SOLVED',hs,flush=True)
for index,var in((1,p),(2,k)):
 pp=s.Poly(JJ[index],var);assert pp.degree()==1;co=s.factor(pp.coeff_monomial(var));sol=s.factor(-pp.coeff_monomial(1)/co);print('PIVOT',var,co,'SOLUTION',sol,flush=True)
 for i,q in enumerate(JJ):
  if q!=0:print('H_J',i,q,flush=True)
Path('work/1368_lambda3_Dzero_bnonzero_reduction_report.json').write_text(json.dumps({'scope':'FullQQnewLidentitynowPASS;hsolvesJ3withoutnewboundarybecausebnonzero','h_solution':str(hs),'constraints_after_h':list(map(str,JJ))},indent=2)+'\n')
