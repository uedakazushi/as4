import json,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix as DM
v=s.symbols('v:15');r,l=s.symbols('r ell');loc=dict(zip(map(str,v),v));loc.update({'r':r,'ell':l});data=json.loads(Path('work/1462_lambda3_onezero_rank4_data.json').read_text());B=[[s.sympify(q,locals=loc)for q in row]for row in data['radical_cross']];odd=[v[j]for j in(2,3,4,5,7,8,9,10,13)];out=[]
for name,lam in[('finite_generic',l),('plus',r),('infinity',None)]:
 lines=[B[1][j]-lam*B[0][j]if lam is not None else B[0][j]for j in range(6)];M=s.Matrix([[s.diff(q,x)for x in odd]for q in lines]);K=s.QQ.frac_field(r,l)if name=='finite_generic'else s.QQ.frac_field(r);E,piv=DM.from_Matrix(M).convert_to(K).rref();minors=[];safe=[]
 for rows in combinations(range(6),5):
  det=s.factor(M[list(rows),list(piv)].det(method='domain-ge'));minors.append({'rows':rows,'determinant':str(det)})
  if det==0:continue
  num,den=det.as_numer_denom();factors=s.factor_list(num,r,l)[1];allowed=[r,l-r]if name=='finite_generic'else[r];okay=all(any(s.cancel(f/a).is_Rational for a in allowed)for f,e in factors)
  if okay:safe.append({'rows':rows,'determinant':str(det)})
 print('ALL_CROSS_MINORS',name,minors,flush=True)
 if name!='finite_generic':
  nz=[s.cancel(s.sympify(q['determinant'],locals={'r':r,'ell':l})).as_numer_denom()[0]for q in minors if q['determinant']!='0'];gg=nz[0]
  for q in nz[1:]:gg=s.gcd(gg,q)
  print('MINOR_NUMERATOR_GCD',name,s.factor(gg),flush=True)
 out.append({'case':name,'pivots':piv,'minors':minors})
Path('work/1486_lambda3_onezero_cross_rank_stratification_report.json').write_text(json.dumps(out,indent=2)+'\n')
for name,lam in [('generic',l),('plus',s.Integer(1)),('minus',-s.Integer(1)),('infinity',None)]:
 lines=[(B[1][j]-lam*B[0][j]if lam is not None else B[0][j]).subs(r,1)for j in range(6)];M=s.Matrix([[s.diff(q,x)for x in odd]for q in lines]);K=s.QQ.frac_field(l)if name=='generic'else s.QQ;E,piv=DM.from_Matrix(M).convert_to(K).rref();EE=E.to_Matrix();free=[j for j in range(9)if j not in piv];sol={str(odd[idx]):str(s.factor(-sum(EE[row,j]*odd[j]for j in free)))for row,idx in enumerate(piv)};print('F0_TRUE_KERNEL',name,'RANK',len(piv),'FREE',[str(odd[j])for j in free],'SOL',sol,flush=True)
