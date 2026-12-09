import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
v=s.symbols('v:15');a=s.Symbol('a');loc={str(x):x for x in v};rec=json.loads(Path('work/1223_lambda3_filtered_Schur_derivation_report.json').read_text());su={v[0]:1,v[4]:2*v[5]+a,v[7]:-v[2],v[8]:2*v[10],v[9]:v[10]+v[13]+v[5]+a/4};variables=[v[j]for j in(2,3,5,10,13)]+[a];polys=[s.factor(s.sympify(p,locals=loc).subs(su,simultaneous=True))for p in rec['constraints']];linear=[];other=[]
for p in polys:
 if p==0:continue
 if s.expand(p.subs(a,0))==0:
  q=s.cancel(p/a);assert s.Poly(q,*variables).total_degree()<=1;linear.append(q);print('CONDITIONAL_LINEAR',s.factor(q),flush=True)
 else:other.append(p);print('CONDITIONAL_REMAINING',s.factor(p),flush=True)
print('LINEAR_COUNT',len(linear),'OTHER',len(other),flush=True);lin=s.Matrix([[s.diff(p,q)for q in variables[:-1]]for p in linear]);field=s.QQ.frac_field(v[1],v[6]);rank=DM.from_Matrix(lin).convert_to(field).rank();print('LINEAR_RANK',rank,flush=True);solution=s.linsolve(linear,variables[:-1]);print('LINEAR_SOLUTION',solution,flush=True);report={'assumptions':'v0=1,v1*v6!=0;A=v4−2v5=a!=0;C=v8−2v10=0,D=v2+v7=0,E=4v10+4v13+v4+2v5−4v9=0. Axis conditions not yet globallyproved.','linear_equations':list(map(str,linear)),'other_equations':list(map(str,other)),'linear_rank':rank,'linear_solution':str(solution)};Path('work/1259_lambda3_conditional_axis_branch_report.json').write_text(json.dumps(report,indent=2)+'\n')
