import json,time,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
r,t,A,C,b,p,c,h,k=s.symbols('r s A C b p c h k');unknown=[p,k,c,h,b];lv={str(q):q for q in(r,t,A,C,*unknown)};data=json.loads(Path('work/1373_lambda3_new_linear_schur_linearization_report.json').read_text());old=json.loads(Path('work/1372_lambda3_old_PL_mod_new_linear_report.json').read_text());lines=[s.sympify(data['linear_constraints'][j],locals=lv)for j in(1,4)]+[s.sympify(q,locals=lv)for q in old['forms']];M=s.Matrix([[s.diff(q,x)for x in unknown]+[q.subs(dict.fromkeys(unknown,0))]for q in lines]);F=s.QQ.frac_field(r,t,A,C);print('FOUR_LINEAR_START',flush=True);start=time.monotonic();E,piv=DM.from_Matrix(M).convert_to(F).rref();EM=E.to_Matrix();print('FOUR_LINEAR_RANK',len(piv),'PIVOTS',piv,'SECONDS',time.monotonic()-start,flush=True);free=[j for j in range(5)if j not in piv];solutions={}
for row,idx in enumerate(piv):
 if idx==5:continue
 q=s.factor(-EM[row,5]-sum(EM[row,j]*unknown[j]for j in free));solutions[str(unknown[idx])]=str(q);print('SOLUTION',unknown[idx],'OPS',s.count_ops(q),'DEN_FACTOR',s.factor(q.as_numer_denom()[1]),flush=True)
Path('work/1374_lambda3_four_linear_elimination_report.json').write_text(json.dumps({'scope':'GenericQQ(r,s,A,C)only;alldenominatorboundariesopen','pivots':piv,'free':[str(unknown[j])for j in free],'solutions':solutions,'rref':[[str(q)for q in row]for row in EM.tolist()]},indent=2)+'\n')
