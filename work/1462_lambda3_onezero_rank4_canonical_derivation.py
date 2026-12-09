import sys,json,time,sympy as s,os,subprocess
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_lambda3');v=D['symbols'];r=s.Symbol('r');K=s.QQ.frac_field(r);odd=[2,3,4,5,7,8,9,10,13];R,*rv=ring([v[j]for j in odd],K);low={v[0]:0,v[1]:1,v[6]:r};high=[v[j]for j in(11,12,14)];loc=dict(zip(map(str,v),v));even=json.loads(Path('certificates/finite_three_simple_lambda3_saturation/even_quadratics.json').read_text());q=[s.expand(s.sympify(p,locals=loc).subs(low))for p in even['quadratic_polynomials']];M=s.Matrix([[s.diff(p,x)for x in high]for p in q]);MI=DM.from_Matrix(M).convert_to(K).inv().to_list();rhs=[R.from_expr(-p.subs(dict.fromkeys(high,0)))for p in q];values={j:R(K.from_sympy(co))for j,co in((0,s.Integer(0)),(1,s.Integer(1)),(6,r))};values.update(dict(zip(odd,rv)));values.update({int(str(x)[1:]):sum((R(MI[j][k])*rhs[k]for k in range(3)),R.zero)for j,x in enumerate(high)})
def evaluate(p):
 out=R.zero
 for mon,co in p.terms():
  term=R(K.convert(co,s.QQ))
  for idx,e in enumerate(mon):
   if e:term*=values[idx]**e
  out+=term
 return out
C=[[evaluate(D['ring'].from_expr(x))for x in row]for row in D['matrix'].tolist()];X=[0,1,2,6,7,9]
for ids in combinations(X,4):
 a,b,c,d=ids;pf=C[a][b]*C[c][d]-C[a][c]*C[b][d]+C[a][d]*C[b][c]
 if pf:break
assert pf and all(not any(m)for m in pf.monoms());Y=[j for j in X if j not in ids]+[3,4,5,8,10,11];AM=DM.from_list([[C[j][k].get((0,)*9,K.zero)for k in ids]for j in ids],K);AI=AM.inv().to_list();SS=[[C[j][k]-sum((C[j][a]*R(AI[ia][ib])*C[bb][k]for ia,a in enumerate(ids)for ib,bb in enumerate(ids)),R.zero)for k in Y]for j in Y];assert SS[0][1]==0;assert all(max(map(sum,SS[a][j].monoms()),default=0)<=1 for a in range(2)for j in range(2,8));Q=[]
for a,b,c,d in combinations(range(8),4):Q.append(SS[a][b]*SS[c][d]-SS[a][c]*SS[b][d]+SS[a][d]*SS[b][c])
oddrec=json.loads(Path('certificates/finite_three_simple_lambda3_saturation/odd_quadratics.json').read_text());Q.extend(evaluate(D['ring'].from_expr(s.sympify(p,locals=loc)))for p in oddrec['quadratic_polynomials']);P=evaluate(D['pfaffian']);print('ONEZERO_RANK4_INPUT','X4',ids,'PF4',pf,'QDEGREES',[max(map(sum,q.monoms()),default=0)for q in Q],'Pterms',len(P),flush=True);Path('work/1462_lambda3_onezero_rank4_data.json').write_text(json.dumps({'scope':'Allonezerolowsnormalizedv0zero,v1one,v6r;F=r-1nonzero','block_indices':ids,'block_Pfaffian':str(pf),'remaining_indices':Y,'constraints':[s.sstr(q.as_expr())for q in Q],'PfSS':s.sstr(P.as_expr()),'high_solutions':{str(v[j]):s.sstr(values[j].as_expr())for j in(11,12,14)},'radical_cross':[[s.sstr(SS[a][j].as_expr())for j in range(2,8)]for a in range(2)]},indent=2)+'\n')
loc['r']=r;bad=[]
for idx,q in enumerate(Q+[P]+[values[j]for j in(11,12,14)]+[SS[a][j]for a in range(2)for j in range(2,8)]):
 old=R.from_expr(s.sympify(str(q),locals=loc));canon=s.sstr(q.as_expr());new=R.from_expr(s.sympify(canon,locals=loc));assert not(q-new)
 if q!=old:bad.append(idx)
print('ROOT_FRACTION_POLY_STRING_MISMATCHES',bad,flush=True)
Path('work/1462_lambda3_onezero_root_roundtrip_report.json').write_text(json.dumps({'status':'PASScanonicalroundtrip','old_string_mismatch_indices':bad},indent=2)+'\n')
