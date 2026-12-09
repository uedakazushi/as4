import sys,json,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_finite_three_simple_lambda3_relative import derive
D=build_model(False,'simple3_lambda3');lv=dict(zip(map(str,D['symbols']),D['symbols']));Q=[]
for name in('odd_quadratics','even_quadratics'):
 rec=json.loads(Path('certificates/finite_three_simple_lambda3_saturation/'+name+'.json').read_text());Q.extend(D['ring'].from_expr(s.sympify(p,locals=lv))for p in rec['quadratic_polynomials'])
data=derive(D,Q);R=data['ring'];lx=dict(zip(map(str,data['symbols']),data['symbols']));old=json.loads(Path('work/1234_lambda3_monomial_S3_coordinates_report.json').read_text());reduced=json.loads(Path('work/1256_lambda3_reduced_Q5_symmetric_data_report.json').read_text());assert data['Pnum']==R.from_expr(s.sympify(old['Pfaffian_numerator'],locals=lx));assert data['constraints']==[R.from_expr(s.sympify(p,locals=lx))for p in reduced['Schur_constraints']+reduced['reduced_Q5']];Path('work/1364_lambda3_optimized_relative_regression_report.json').write_text(json.dumps({'status':'PASS','all17constraints_and_Pnum_equal_previous_exact_outputs':True,'method':'TermwiseHclearing;eachsourcemonomialhashighdegree<=1checked;noGFsubstitution'},indent=2)+'\n');print('PASS:all17relativeequationsandPfaffiannumeratorequalpreviousQQpolynomials',flush=True)
