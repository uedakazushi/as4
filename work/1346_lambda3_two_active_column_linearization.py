import sympy as s,json,time
from pathlib import Path
from itertools import combinations_with_replacement
from sympy.polys.matrices import DomainMatrix as DM
v=s.symbols('v:15');r,t,A,C=s.symbols('r s A C');unknown=[v[j]for j in(2,3,5,9,10,13)];loc=dict(zip(map(str,v),v));rec=json.loads(Path('work/1223_lambda3_filtered_Schur_derivation_report.json').read_text());su={v[0]:1,v[1]:r,v[6]:t,v[7]:-v[2],v[4]:2*v[5]+A,v[8]:2*v[10]+C};hs={v[int(k[1:])]:s.sympify(text,locals=loc)for k,text in rec['high_solutions'].items()};polys=[s.cancel(s.sympify(p,locals=loc).subs(su,simultaneous=True))for p in rec['constraints']]
for text in json.loads(Path('certificates/finite_three_simple_lambda3_saturation/even_quadratics.json').read_text())['quadratic_polynomials']:polys.append(s.cancel(s.sympify(text,locals=loc).subs(hs,simultaneous=True).subs(su,simultaneous=True)))
K=s.QQ.frac_field(r,t);full=s.QQ.frac_field(r,t,A,C);mons=[x*y for x,y in combinations_with_replacement(unknown,2)];pp=[s.Poly(p,*unknown,domain=full)for p in polys];M=s.Matrix([[p.coeff_monomial(m)for m in mons]for p in pp]);assert not any(c.free_symbols&{A,C}for c in M);N=DM.from_Matrix(M.T).convert_to(K).nullspace().to_Matrix();print('PURE_FIBER_QUADRATIC_RANK',15-N.rows,'LINEAR_COMBINATIONS',N.rows,flush=True);linear=[]
for row in N.tolist():
 p=s.cancel(sum(c*poly for c,poly in zip(row,polys)));assert s.Poly(p,*unknown,domain=full).total_degree()<=1;linear.append(p)
LL=s.Matrix([[s.diff(p,x)for x in unknown]for p in linear]);DD=DM.from_Matrix(LL).convert_to(full);E,piv=DD.transpose().rref();print('LINEAR_SYSTEM_RANK',len(piv),'INDEPENDENT_ROWS',piv,flush=True);report={'scope':'Dcolumnzero;A,Cbothactivegenericlowonly;notexclusionyet.','quadratic_rank':15-N.rows,'linear_constraints':list(map(str,linear)),'linear_rank':len(piv),'independent_rows':piv}
if len(piv)==6:
 det=s.factor(LL[list(piv),:].det(method='domain-ge'));print('ACTIVE_COLUMN_DETERMINANT',det,flush=True);report['linear_determinant']=str(det)
Path('work/1346_lambda3_two_active_column_linearization_report.json').write_text(json.dumps(report,indent=2)+'\n')
