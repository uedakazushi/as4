"""Exact factor inventory of intrinsic generic construction norms, distinct from pivot norms."""
import sys,json,runpy,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import fmpq,fmpq_poly
start=time.monotonic();ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False});B=ns['B'];t=ns['t']
def upoly(q):
 d=q.to_dict();n=max((int(m[0])for m in d),default=0);vec=[fmpq(0)]*(n+1)
 for m,c in d.items():vec[int(m[0])]=c
 return fmpq_poly(vec)
def factors(poly):
 lc,fac=upoly(poly).factor();out=[]
 for q,e in fac:
  expr=sum(s.Rational(str(q[j]))*t**j for j in range(q.degree()+1));out.append({'polynomial':str(expr),'degree':q.degree(),'exponent':e,'coefficients_ascending':[str(q[j])for j in range(q.degree()+1)]})
 return {'constant':str(lc),'factors':out}
records=[]
values={'f_norm_F4_to_base':ns['f'].norm().norm(),'P_scaled_norm_F4_to_base':ns['normP'],'J_cubic_g_norm_F4_to_base':ns['g'].norm().norm(),'r_square_norm_H_to_base':ns['S'].norm(),'eta_square':B(ns['Delta'])}
for name,value in values.items():
 assert value;num=value.real if not value.imag else value.real*value.real+value.imag*value.imag;den=value.den if not value.imag else value.den*value.den;rec={'name':name,'imaginary_numerator_zero':not bool(value.imag),'numerator':factors(num),'denominator':factors(den)};records.append(rec);print('INTRINSIC_GENERIC_NORM_FACTORS',name,[(q['polynomial'],q['exponent'])for q in rec['numerator']['factors']],'DEN',[(q['polynomial'],q['exponent'])for q in rec['denominator']['factors']],flush=True)
Path('work/2489_binary_generic_low_exception_inventory.json').write_text(json.dumps({'scope':'Exact intrinsic generic tower/f/P/J norms only; candidate residual minor and finiteflag rawrank exceptions still tocheck','records':records,'seconds':time.monotonic()-start},indent=2)+'\n');print('PASS INTRINSIC_GENERIC_NORM_FACTOR_INVENTORY',time.monotonic()-start,flush=True)
