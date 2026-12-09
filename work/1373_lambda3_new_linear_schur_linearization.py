import json,sympy as s,time
from pathlib import Path
from itertools import combinations_with_replacement
from sympy.polys.matrices import DomainMatrix as DM
r,t,A,C,b,p,c,h,k=s.symbols('r s A C b p c h k');unknown=[b,p,c,h,k];loc={str(q):q for q in(r,t,A,C,*unknown)};data=json.loads(Path('work/1370_lambda3_Dzero_new_linear_generic_469762049_data.json').read_text());polys=[s.sympify(q,locals=loc)for q in data['constraints'][:12]+data['constraints'][14:]];assert len(polys)==15;K=s.QQ.frac_field(r,t);F=s.QQ.frac_field(r,t,A,C);mons=[x*y for x,y in combinations_with_replacement(unknown,2)];pp=[s.Poly(q,*unknown,domain=F)for q in polys];M=s.Matrix([[q.coeff_monomial(m)for m in mons]for q in pp]);assert not any(co.free_symbols&{A,C}for co in M);N=DM.from_Matrix(M.T).convert_to(K).nullspace();N=N.rref()[0].to_Matrix();print('NEW_LINEAR_QUADRATIC_RANK',15-N.rows,flush=True);linear=[]
for row in N.tolist():
 q=s.factor(s.cancel(sum(co*q for co,q in zip(row,polys))));assert s.Poly(q,*unknown,domain=F).total_degree()<=1;linear.append(q);print('NECESSARY_LINEAR',q,flush=True)
Path('work/1373_lambda3_new_linear_schur_linearization_report.json').write_text(json.dumps({'scope':'NecessaryoverQQ(r,s),lowdenominatorsnotcovered','linear_constraints':list(map(str,linear)),'combination_coefficients':[[str(q)for q in row]for row in N.tolist()]},indent=2)+'\n')
