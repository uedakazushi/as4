from pathlib import Path
import sys,json,gzip,time
sys.path.insert(0,str(Path('code').resolve()))
import sympy as S
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
from first_I_resonant_third_degree2_Koszul import decode,encode
from first_I_resonant_third_degree40_open import complete_norm,qqpoly
st=time.monotonic();lit=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_uniform_Koszul_literals.json.gz','rt'));raw=json.load(open('work/5041_fresh_third_source.json'));proper=json.load(open('work/5075_third_B14_regular_model.json'));B=GaussianMultivariateFunctionField(S.Symbol('u'));K=IteratedQuadraticAlgebra(B,2);E=IteratedQuadraticAlgebra(K,decode(lit['s_square'],K));F=IteratedQuadraticAlgebra(E,decode(lit['f_square'],E));W=[decode(v,F)for v in raw['W']];lam=W[1];assert not lam.b;normalized=[v/lam for v in W];Fn=IteratedQuadraticAlgebra(E,decode(proper['eta_square'],E));Wp=[decode(v,Fn)for v in proper['W']];gq=qqpoly('2*u^2+20*u+1');d40=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_degree40_open_literals.json.gz','rt'));gb=next(qqpoly(s)for s in d40['degree40_factors']if qqpoly(s).degree()==14);out={}
u=K(B(S.Symbol('u')));r=K.generator;alpha=3+2*r;delta=3-2*r;difference=(u*(alpha*u+1+delta)**3-((1+alpha)*u+delta)**3)/u**2;n,d=complete_norm(difference)
for name,values,g in [('qplus',normalized,gq),('B14',Wp,gb)]:
 assert n.gcd(g).degree()==0 and d.gcd(g).degree()==0
 for j,v in enumerate(values):
  if not v.a.b:continue
  # The even eta parity coordinate is an actual normalized top coordinate.
  assert not v.b
  a,b=complete_norm(v.a.b)
  if a.gcd(g).degree()or b.gcd(g).degree():continue
  out[name]={'normalized_top_word_index':j,'eta_even_Y_coefficient':encode(v.a.b),'Y_coefficient_full4_norm_numerator':str(a),'Y_coefficient_full4_norm_denominator':str(b),'Y_recovery':'Y=(normalized_top_word - eta_even_constant)/eta_even_Y_coefficient','source_projection_x3_not_equals_y3_unit':True};print('PASS_EXACT_Y_RECOVERY_ON_WHOLE_EXCEPTION_CHART',name,j,time.monotonic()-st,flush=True);break
 else:raise AssertionError(('NO_SINGLE_Y_UNIT_COORDINATE',name))
record={'status':'PASS_EXACT_Y_COORDINATE_SEPARATION_QPLUS_AND_B14','witnesses':out,'scope':'No Yplus/Yminus image alias after projective eta-sign quotient at these coordinate charts; conditional on fixed projection/r/u. Not full closed isomorphism classification.','seconds':time.monotonic()-st};Path('work/5094_third_Y_separation_at_coordinate_exception_charts.json').write_text(json.dumps(record,indent=2)+'\n');print(record['status'],record['seconds'],flush=True)
