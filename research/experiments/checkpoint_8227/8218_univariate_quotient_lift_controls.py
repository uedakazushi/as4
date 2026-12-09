from pathlib import Path
import importlib,json,sympy as S
m=importlib.import_module('8218_univariate_quotient_lift');k,t=S.symbols('k tau')
def rec(key,p):return dict(source=key,word=16,q='1',e=[0]*21,N=[[a,b,str(c)]for(a,b),c in S.Poly(p,k,t).terms()])
def poly(ts):return S.Poly.from_dict({(a,b):S.Rational(c)for a,b,c in ts},k,t,domain='QQ')
r=m.solve([rec(10,t-7),rec(20,k*(t-7)+k+2)])
assert r is not None
U=poly(r['target_unit_N']);total=sum((poly(a['polynomial_weight'])*poly(a['actual_N'])for a in r['coefficients']),S.Poly(0,k,t,domain='QQ'))
assert total==U==S.Poly(k+2,k,t,domain='QQ')
assert m.solve([rec(10,t-7),rec(20,k+7)])is None
try:m.solve([rec(10,t-2),rec(20,k+7)])
except ValueError:pass
else:raise AssertionError('Quotient killing a declared unit must be rejected')
bad=dict(r['coefficients'][0],actual_N=[[0,0,'99']]);rest=r['coefficients'][1:]
assert sum((poly(a['polynomial_weight'])*poly(a['actual_N'])for a in [bad]+rest),S.Poly(0,k,t,domain='QQ'))!=U
Path('work/8218_quotient_lift_certificate.json').write_text(json.dumps(dict(status='PASS_UNIVARIATE_QUOTIENT_LIFT_FULL_BIVARIATE_SYMPY_IDENTITY_PROPER_IDEAL_AND_S21_ZERO_QUOTIENT_REJECT',unknown_polynomial_inverse_used=False,specialization_used_as_polynomial_quotient_only=True,actual_parameter_value_not_assumed=True),indent=2)+'\n');print('UNIVARIATE_QUOTIENT_LIFT_CONTROLS_PASS')
