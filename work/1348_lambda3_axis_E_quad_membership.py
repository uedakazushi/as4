import sympy as s,json,time
from pathlib import Path
from itertools import combinations_with_replacement
from sympy.polys.matrices import DomainMatrix as DM
v=s.symbols('v:15');r,t,a=s.symbols('r s a');loc=dict(zip(map(str,v),v));unknown=[v[j]for j in(2,3,5,9,10,13)]+[a];rec=json.loads(Path('work/1223_lambda3_filtered_Schur_derivation_report.json').read_text());su={v[0]:1,v[1]:r,v[6]:t,v[7]:-v[2],v[4]:2*v[5]+a,v[8]:2*v[10]};hs={v[int(k[1:])]:s.sympify(p,locals=loc)for k,p in rec['high_solutions'].items()};polys=[s.cancel(s.sympify(p,locals=loc).subs(su,simultaneous=True))for p in rec['constraints']]
for text in json.loads(Path('certificates/finite_three_simple_lambda3_saturation/even_quadratics.json').read_text())['quadratic_polynomials']:polys.append(s.cancel(s.sympify(text,locals=loc).subs(hs,simultaneous=True).subs(su,simultaneous=True)))
K=s.QQ.frac_field(r,t);mons=[x*y for x,y in combinations_with_replacement(unknown,2)]+[1];M=DM.from_Matrix(s.Matrix([[s.Poly(p,*unknown,domain=K).coeff_monomial(m)for m in mons]for p in polys])).convert_to(K);tar=s.Poly(a*(a+4*v[5]+4*v[10]+4*v[13]-4*v[9]),*unknown,domain=K);T=DM.from_Matrix(s.Matrix([[tar.coeff_monomial(m)for m in mons]])).convert_to(K);E,piv=M.rref();rank=len(piv);EE=E.extract(range(rank),range(len(mons)));res=T-T.extract([0],piv)*EE;member=res.is_zero_matrix;print('AXIS_AE_QUADRATIC_SPAN',rank,member,flush=True);report={'scope':'v0one,lowgenericr,s,D=Czero;A=aactive.','rank':rank,'target_in_span':member}
if member:
 _,rr=M.extract(range(M.shape[0]),piv).transpose().rref();B=M.extract(rr,piv).transpose();coeff=B.inv()*T.extract([0],piv).transpose();assert(coeff.transpose()*M.extract(rr,range(len(mons)))-T).is_zero_matrix;den=s.Integer(1)
 for c in coeff.to_Matrix():den=s.lcm(den,s.denom(c))
 report.update({'selected_sources':rr,'coefficients':list(map(str,coeff.to_Matrix())),'denominator':str(s.factor(den)),'full_QQ_function_field_identity_verified':True});print('DENOMINATOR',s.factor(den),flush=True)
Path('work/1348_lambda3_axis_E_quad_membership_report.json').write_text(json.dumps(report,indent=2)+'\n')
