from pathlib import Path
import sys,json,gzip,time,functools
sys.path.insert(0,str(Path('code').resolve()))
import sympy as S
from flint import fmpq_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
from first_I_resonant_third_degree2_Koszul import decode
from first_I_resonant_third_degree27_open import compact_recovery
from first_I_resonant_third_degree40_open import complete_norm,qqpoly
st=time.monotonic();parent=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_uniform_Koszul_literals.json.gz','rt'));raw=json.load(open('work/5041_fresh_third_source.json'));B=GaussianMultivariateFunctionField(S.Symbol('u'));K=IteratedQuadraticAlgebra(B,2);E=IteratedQuadraticAlgebra(K,decode(parent['s_square'],K));F=IteratedQuadraticAlgebra(E,decode(parent['f_square'],E));W=[decode(v,F)for v in raw['W']];R=[[decode(v,F)for v in row]for row in raw['R']];C,P=compact_recovery({'B':B,'K':K,'F':F,'W':W,'R':R});u=K(B(S.Symbol('u')));assert C[1][4]==F(1/u);s=F(u*u)*C[0][5];assert not s.b;n,d=complete_norm(s);print('RAW_S_FULL16_NORM_FACTORS_NUM',[(str(f),e)for f,e in n.factor()[1]],flush=True);print('RAW_S_FULL16_NORM_FACTORS_DEN',[(str(f),e)for f,e in d.factor()[1]],flush=True)
gcd=None;witnesses=[]
for i,row in enumerate(C):
 for j,v in enumerate(row):
  if j<=i or v.b or not v.a.b:continue
  # Normalize the projective line by C14=1/u; g then fixes eta-even values.
  bb=(v*F(u)).a.b;a,b=complete_norm(bb)
  old=gcd;gcd=a if gcd is None else gcd.gcd(a);witnesses.append({'entry':[i,j],'Y_coefficient_norm_numerator':str(a),'Y_coefficient_norm_denominator':str(b)})
  if old is None or gcd.degree()!=old.degree():print('EVEN_Y_NORM_GCD_DEGREE',i,j,gcd.degree(),time.monotonic()-st,flush=True)
  if gcd.degree()==0:break
 if gcd is not None and gcd.degree()==0:break
out={'status':'PASS_EXACT_S_COORDINATE_AND_ETA_EVEN_Y_COEFFICIENT_NORM_GCD','raw_S_norm_numerator':str(n),'raw_S_norm_denominator':str(d),'Y_coefficient_norm_gcd':str(gcd),'Y_coefficient_norm_gcd_factors':[[str(f),e]for f,e in gcd.factor()[1]],'witnesses':witnesses,'seconds':time.monotonic()-st};Path('work/5095_third_S_coordinate_and_even_Y_gcd.json').write_text(json.dumps(out,indent=2)+'\n');print('FINAL_EVEN_Y_GCD_FACTORS',out['Y_coefficient_norm_gcd_factors'],time.monotonic()-st,flush=True)
