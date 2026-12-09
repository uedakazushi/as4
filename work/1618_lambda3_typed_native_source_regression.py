import json,sys,sympy as s,time
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_finite_three_simple_lambda3_axis_family import build_family
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
start=time.monotonic();D=build_family(True);old=D['field'];K=GaussianMultivariateFunctionField(*D['parameters']);source=json.loads(Path('work/1323_lambda3_rational_parameter_family_report.json').read_text());q,t=D['parameters'];loc={'q':q,'s':t};checks=0
for co,text in zip(D['W_field']+sum(D['relations_field'],[]),sum(source['W'],[])+sum(source['R'],[])):
 assert not(K.from_fraction_field(old,co)-K.from_sympy(s.sympify(text,locals=loc)));checks+=1
assert checks==352;Path('work/1618_lambda3_typed_native_source_regression_report.json').write_text(json.dumps({'status':'PASS','scope':'NewquadraticsourceAPIretainsalloldW/RandtypednativeRFconversionmatchesindependentexpressionconversion.','coefficient_checks':checks,'elapsed_seconds':time.monotonic()-start},indent=2)+'\n');print('TYPED_NATIVE_FULL_SOURCE_REGRESSION_PASS',checks,time.monotonic()-start,flush=True)
