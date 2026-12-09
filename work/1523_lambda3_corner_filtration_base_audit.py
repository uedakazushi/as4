import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from apolar_quadratic_cover_filtration import QuadraticFunctionField
u,t=s.symbols('u T');K=s.QQ_I.frac_field(u);F=QuadraticFunctionField(s.Poly(t*t-(8*u*u-2),t,domain=K));rec=json.loads(Path('work/1519_lambda3_corner_uniform_filtration_report.json').read_text());inp=json.loads(Path('work/1519_lambda3_corner_uniform_filtration_inputs.json').read_text());B=s.Poly(u*(4*u*u+1)*(4*u*u-1)*(32*u**4-8*u*u+1),u,domain=s.QQ_I)
def unit(expr):
 p=s.Poly(expr,u,domain=s.QQ_I)
 while p.degree()>0:
  g=p.gcd(B)
  if g.degree()==0:return False
  p=p.exquo(g)
 return bool(p)
for text in rec['norm_units']:
 num,den=s.cancel(s.sympify(text,locals={'u':u})).as_numer_denom();assert unit(num)and unit(den)
checks=0
for rows in[list(inp['points'])]+list(inp['subspaces'].values()):
 for row in rows:
  for text in row:
   co=F.from_sympy(s.sympify(text,locals={'u':u,'T':t}))
   for c in co.rep.to_list():assert unit(c.denom.as_expr())
   checks+=1
print('MINIMAL_BASE_AUDIT_PASS','NORMS',len(rec['norm_units']),'INPUT_COEFFICIENTS',checks,'BASE',s.factor(B.as_expr()),flush=True);Path('work/1523_lambda3_corner_filtration_base_audit_report.json').write_text(json.dumps({'scope':'Allinputcoefficientsandallinvertedpivotnormsverifiedontighterbase;ringoperationsandnormdivisionpreserveregularityinductively','base':str(B.as_expr()),'norms_checked':len(rec['norm_units']),'input_coefficients_checked':checks,'removed_unneeded_factor':'8u²+1'},indent=2)+'\n')
