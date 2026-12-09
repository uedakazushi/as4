import json,sympy as s
from pathlib import Path
u=s.Symbol('u');cases=[('conic2','work/1465_lambda3_onezero_curve_conic2_hilbert_report.json',u*(u-1)*(u+1)*(u*u+1)),('line','work/1456_lambda3_onezero_curve_line_hilbert_report.json',u*(u-1)*(u+1)*(u*u+1))];f0=json.loads(Path('work/1496_lambda3_onezero_F0_finite_generic_hilbert_report.json').read_text());lf=s.sympify(f0['ell'],locals={'u':u});base=s.cancel((lf-1)*(lf+1)*(lf*lf+1)*(lf*lf+4*lf+1)*(3*lf*lf+4*lf+3));num,den=base.as_numer_denom();b=s.Poly(num*den,u,domain=s.QQ_I).sqf_part().as_expr();cases.append(('F0finite','work/1496_lambda3_onezero_F0_finite_generic_hilbert_report.json',b));report=[]
for name,path,base in cases:
 data=json.loads(Path(path).read_text());B=s.Poly(base,u,domain=s.QQ_I);checks=0;bad=[];values=sum(data['relations'],[])
 values+=list(data.get('odd_coordinates_over_scale',{}).values())+list(data.get('high_coordinates',{}).values())+list(data.get('values_over_z_for_odd',{}).values())
 if 'scale_squared'in data:values.extend([data['scale_squared'],'1/('+data['scale_squared']+')'])
 if 'T'in data:values.extend([data['T'],'1/('+data['T']+')'])
 for text in values:
  num,den=s.cancel(s.sympify(text,locals={'u':u})).as_numer_denom();p=s.Poly(den,u,domain=s.QQ_I)
  while p.degree()>0:
   g=p.gcd(B)
   if g.degree()==0:bad.append(str(s.factor(p.as_expr())));break
   p=p.exquo(g)
  checks+=1
 print('DENOMINATOR_AUDIT',name,'CHECKS',checks,'UNCOVERED',sorted(set(bad)),flush=True);report.append({'case':name,'base':str(s.factor(base)),'checks':checks,'uncovered_denominators':sorted(set(bad)),'scope':'Semicontinuityisvalidonthismodel-definedbase;canonicalcoverageisseparateandrank6isfromnonzeroPfSS.'})
Path('work/1517_lambda3_curve_denominator_semicontinuity_audit_report.json').write_text(json.dumps(report,indent=2)+'\n');assert all(not q['uncovered_denominators']for q in report)
