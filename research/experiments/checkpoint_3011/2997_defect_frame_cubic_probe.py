from pathlib import Path
import sys,json,time,sympy as s
sys.path.insert(0,'code')
from flint import fmpq_mpoly,fmpq_mpoly_ctx,fmpq
from exact_laurent_parameter_polynomial import LaurentParameterPolynomialSpace
ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['xi','eta']),ordering='lex');g=ctx.gens();space=LaurentParameterPolynomialSpace(ctx,12);xi,eta,rho,t=s.symbols('xi eta rho t',real=True);model=json.loads(Path('work/2887_reduced_B_model.json').read_text());forms=[];back=[]
def param(expr):return ctx.from_dict({(0,)*12+m:fmpq(str(c))for m,c in s.Poly(s.cancel(expr),xi,eta,domain=s.QQ).terms()})
for j in range(12):
 if j in [9,11]:forms.append(g[-1]*g[j]);back.append(g[-1]*g[j]);continue
 ex=s.expand(s.sympify(model['coordinates'][j],locals={'xi':xi,'eta':eta,'rho':rho}).subs(rho,xi+2*t));a=s.diff(ex,t);b=ex.subs(t,0);A=param(eta*a);B=param(eta*b);forms.append(g[-1]*g[j]+A*g[9]+B*g[11]);back.append(g[-1]*g[j]-A*g[9]-B*g[11])
assert all(forms[j].compose(*back,*g[-2:])==g[-1]**2*g[j]for j in range(12))
v=json.loads(Path('work/2987_fresh_original_new_cubic_replay.json').read_text());c=space.from_record(v['results'][0]['new_cubic']);start=time.monotonic();p=c.p.compose(*forms,*g[-2:]);out=space.element(p,c.x,c.e-3);assert out.p.compose(*back,*g[-2:])==c.p*g[-2]**(c.x-out.x)*g[-1]**(c.e+3-out.e)
print('DEFECT_FRAME_TERMS',len(c.p),len(out.p),'SECONDS',time.monotonic()-start,flush=True)
record={'status':'EXACT_ETA_UNIT_INVERTIBLE_FULL_B_DEFECT_FRAME','forms_eta_cleared':[str(p)for p in forms],'inverse_eta_cleared':[str(p)for p in back],'probe_cubic':out.encode(),'old_terms':len(c.p),'new_terms':len(out.p),'seconds':time.monotonic()-start};Path('work/2997_defect_frame_cubic_probe.json').write_text(json.dumps(record,indent=2)+'\n')
