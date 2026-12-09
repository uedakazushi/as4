import sys,json,sympy as s,time
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
from apolar_quadratic_cover_filtration import QuadraticFunctionField
r,t,T,n=s.symbols('r s T n');K=s.QQ_I.frac_field(r,t);F=QuadraticFunctionField(s.Poly(T*T-r*r+t*t-1,T,domain=K));B=s.QQ_I.frac_field(n);nf=B.from_sympy(n);rf=-nf*nf/2;sf=B.one-nf*nf/2
@lru_cache(None)
def base(co):
 def polynomial(p):
  ans=B.zero
  for (a,b),c in p.terms():ans+=B.convert(c,s.QQ_I)*rf**a*sf**b
  return ans
 return polynomial(co.numer)/polynomial(co.denom)
@lru_cache(None)
def convert(text):
 z=F.from_sympy(s.sympify(text,locals={'r':r,'s':t,'T':T}));ans=B.zero
 for c in z.rep.to_list():ans=ans*nf+base(c)
 return ans
rec=json.loads(Path('work/1321_lambda3_conditional_family_model_report.json').read_text());RR=[[convert(c)for c in row]for row in rec['R_after_d_over_a']];WW=[[convert(c)for c in row]for row in rec['W_after_d_over_a']];AA=convert(rec['a_squared']);P=convert(rec['PfSS_over_a']);report={'scope':'ConditionaladditivecurveofAaxisflag010;ASregularity/fullcoveragepending.','low':'v0=1,v1=-n²/2,v6=1-n²/2','a_squared':str(s.factor(B.to_sympy(AA))),'PfSS_over_a':str(s.factor(B.to_sympy(P))),'R':[[str(B.to_sympy(c))for c in row]for row in RR],'W':[[str(B.to_sympy(c))for c in row]for row in WW]};Path('work/1329_lambda3_additive_curve_model_report.json').write_text(json.dumps(report,indent=2)+'\n');print('ADDITIVE_CURVE_MODEL_READY','A2',report['a_squared'],'P/a',report['PfSS_over_a'],flush=True)
