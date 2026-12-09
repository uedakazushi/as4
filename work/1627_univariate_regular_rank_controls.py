import sys,json,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_univariate_regular_rank import verify_rank_by_minor_gcd
n=s.Symbol('n');K=GaussianMultivariateFunctionField(n);F=s.QQ_I.frac_field(n);one=F.field.ring.one
r=verify_rank_by_minor_gcd([[K.from_sympy(n)],[K.from_sympy(n-1)]],1,K,F,one,'collective_minor_unit');assert len(r['selected_minors'])==2
try:verify_rank_by_minor_gcd([[K.from_sympy(n)],[K.from_sympy(n*n)]],1,K,F,one,'proper_rank_drop_control')
except AssertionError as error:assert error.args[0][0]=='Nonunitmaximalminorgcd'
else:raise AssertionError('Rankdropatn0mustberejected')
verify_rank_by_minor_gcd([[K.from_sympy(n)],[K.from_sympy(n*n)]],1,K,F,F.field.ring.from_expr(n),'localized_rank_drop_removed')
verify_rank_by_minor_gcd([[K.from_sympy(1/(n+s.I))]],1,K,F,F.field.ring.from_expr(n+s.I),'complex_pole_localized')
try:verify_rank_by_minor_gcd([[K.from_sympy(1/(n+s.I))]],1,K,F,one,'unlocalized_pole_control')
except AssertionError as error:assert error.args[0][0]=='Nonregularinput'
else:raise AssertionError('Unlocalizedpolemustberejected')
Path('work/1627_univariate_regular_rank_controls_report.json').write_text(json.dumps({'status':'PASS','checks':5,'scope':'Collectiveminorgcd/localization/actualrankdropandpolepositive-negativecontrols;nogeometricclaim.'},indent=2)+'\n');print('UNIVARIATE_REGULAR_RANK_CONTROLS_PASS',flush=True)
