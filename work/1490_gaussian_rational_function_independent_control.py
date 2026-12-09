import sys,json,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from exact_gaussian_rational_function import GaussianRationalFunctionField
u=s.Symbol('u');F=GaussianRationalFunctionField(u);K=s.QQ_I.frac_field(u);expressions=[s.Integer(0),s.Integer(1),s.I,-s.I,s.Rational(-3,5),(u+s.I)/(u-1),(u**2+1)/(-u)]+[((u+j+1)+s.I*(u*u-j))/(u*u+(j+1)*u+j+2)for j in range(6)];count=0
for e in expressions:
 a=F.from_sympy(e);assert not(K.from_sympy(F.to_sympy(a))-K.from_sympy(e));assert F.from_sympy(F.to_sympy(a))==a
 for g in expressions:
  b=F.from_sympy(g)
  for native,expected in[(a+b,K.from_sympy(e)+K.from_sympy(g)),(a-b,K.from_sympy(e)-K.from_sympy(g)),(a*b,K.from_sympy(e)*K.from_sympy(g))]+([(a/b,K.from_sympy(e)/K.from_sympy(g))]if g!=0 else[]):
   assert not(K.from_sympy(F.to_sympy(native))-expected);count+=1
assert not F.zero and F.one/F.one==F.one;assert F(s.I)**2==F(-1)
Path('work/1490_gaussian_rational_function_independent_control_report.json').write_text(json.dumps({'status':'PASS','independent_SymPy_QQI_u_exact_arithmetic_comparisons':count,'includes_zero_negative_denominator_and_complex_norm_division':True},indent=2)+'\n');print('PASS:nativeGaussianQQ(u)independentexactcomparisons',count,flush=True)
