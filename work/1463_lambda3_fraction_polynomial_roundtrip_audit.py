import json,sympy as s
from pathlib import Path
from sympy.polys.rings import ring
cases=[]
for name in('finite_generic','plus','minus','infinity'):cases.append(('atlas_'+name,Path('work/1430_lambda3_onezero_'+name+'_data.json'),Path('work/1430_lambda3_onezero_'+name+'.sing'),['r','ell']if name=='finite_generic'else['r'],'P'))
for name in('line','conic1','conic2'):cases.append(('curve_'+name,Path('work/1455_lambda3_onezero_curve_'+name+'_data.json'),Path('work/1455_lambda3_onezero_curve_'+name+'.sing'),['u'],'P'))
summary=[]
for name,dp,sp,params,pkey in cases:
 data=json.loads(dp.read_text());free=data['free'];syms=s.symbols(' '.join(params+free+['z']));loc=dict(zip(params+free+['z'],syms));K=s.QQ.frac_field(*[loc[q]for q in params]);R,*_=ring([loc[q]for q in free],K);src=sp.read_text().split('ideal J=',1)[1].split(';ideal G=',1)[0];parts=src.split(',');parsed=[s.sympify(q.replace('number(','(').replace('^','**'),locals=loc)for q in parts];actual=[];bad=[];pos=0
 for idx,text in enumerate(data['constraints']):
  old=R.from_expr(s.sympify(text,locals=loc))
  if old:
   new=R.from_expr(parsed[pos]);pos+=1
  else:new=R.zero
  canonical=s.sstr(new.as_expr());assert not(new-R.from_expr(s.sympify(canonical,locals=loc)));actual.append(canonical)
  if new!=old:bad.append(idx)
 assert pos==len(parsed)-1;P=R.from_expr(s.diff(parsed[-1],loc['z']));oldP=R.from_expr(s.sympify(data[pkey],locals=loc));Pbad=P!=oldP;data['constraints']=actual;data[pkey]=s.sstr(P.as_expr());data['canonical_roundtrip_verified']=True;data['old_string_bad_indices']=bad;data['old_P_string_bad']=Pbad;Path('work/1463_lambda3_'+name+'_canonical_data.json').write_text(json.dumps(data,indent=2)+'\n');summary.append({'case':name,'bad_constraint_indices':bad,'Pbad':Pbad});print('FRACTION_STRING_AUDIT',name,bad,'Pbad',Pbad,flush=True)
Path('work/1463_lambda3_fraction_polynomial_roundtrip_audit_report.json').write_text(json.dumps({'scope':'ExactcoefficientserializationfromtypedSingularinputandcanonicalas_exprroundtrip;noCASidealclaim','cases':summary},indent=2)+'\n')
