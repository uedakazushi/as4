import sys,json,sympy as s,time
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
from apolar_quadratic_cover_filtration import QuadraticFunctionField
r,t,T,q=s.symbols('r s T q');K=s.QQ_I.frac_field(r,t);F=QuadraticFunctionField(s.Poly(T*T-r*r+t*t-1,T,domain=K));B=s.QQ_I.frac_field(q,t);rfun=B.from_sympy((q*(t+1)+(t-1)/q)/2);Tfun=B.from_sympy((q*(t+1)-(t-1)/q)/2);ss=B.from_sympy(t);assert Tfun*Tfun==rfun*rfun-ss*ss+B.one
@lru_cache(None)
def base(co):
 def polynomial(p):
  ans=B.zero
  for (a,b),c in p.terms():ans+=B.convert(c,s.QQ_I)*rfun**a*ss**b
  return ans
 return polynomial(co.numer)/polynomial(co.denom)
@lru_cache(None)
def convert(text):
 z=F.from_sympy(s.sympify(text,locals={'r':r,'s':t,'T':T}));cc=z.rep.to_list();ans=B.zero
 for c in cc:ans=ans*Tfun+base(c)
 return ans
rec=json.loads(Path('work/1321_lambda3_conditional_family_model_report.json').read_text());start=time.monotonic();RR=[[convert(c)for c in row]for row in rec['R_after_d_over_a']];print('RELATIONS_RATIONALIZED',round(time.monotonic()-start,2),flush=True);WW=[[convert(c)for c in row]for row in rec['W_after_d_over_a']];print('POTENTIAL_RATIONALIZED',round(time.monotonic()-start,2),flush=True);W=[c for row in WW for c in row];ii=B.from_sympy(s.I)
for j in range(256):
 word=[j//64,j//16%4,j//4%4,j%4];left=word[1:]+word[:1];k=sum(a*4**(3-i)for i,a in enumerate(left));assert W[j]+ii*W[k]==B.zero
AA=convert(rec['a_squared']);P=convert(rec['PfSS_over_a']);print('RATIONALIZED_A2',s.factor(B.to_sympy(AA)),'PFACTOR',s.factor(B.to_sympy(P)),flush=True);den=B.field.ring.one
for co in [c for row in RR+WW for c in row]:den=den.lcm(co.denom)
report={'scope':'RationalparametrizationofconditionalAaxisflag010candidatefamily;coverageandASregularitystillopen.','original_r':'(q*(s+1)+(s-1)/q)/2','original_T':'(q*(s+1)-(s-1)/q)/2','squared_odd_scale':str(s.factor(B.to_sympy(AA))),'PfSS_over_a':str(s.factor(B.to_sympy(P))),'all_coefficients_common_denominator':str(s.factor(den.as_expr(),extension=s.I)),'R':[[str(B.to_sympy(c))for c in row]for row in RR],'W':[[str(B.to_sympy(c))for c in row]for row in WW]};Path('work/1323_lambda3_rational_parameter_family_report.json').write_text(json.dumps(report,indent=2)+'\n');print('RATIONALIZED_TWO_PARAMETER_FAMILY_PASS',flush=True)
