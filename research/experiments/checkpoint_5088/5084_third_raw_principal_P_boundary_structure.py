from pathlib import Path
import sys,json,gzip,time
sys.path.insert(0,str(Path('code').resolve()))
import sympy as S
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
from first_I_resonant_third_degree2_Koszul import decode,encode
from first_I_resonant_third_degree27_open import compact_recovery
from first_I_resonant_third_degree40_open import qqpoly,leafpoly
st=time.monotonic();lit=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_uniform_Koszul_literals.json.gz','rt'));raw=json.load(open('work/5041_fresh_third_source.json'));B=GaussianMultivariateFunctionField(S.Symbol('u'));K=IteratedQuadraticAlgebra(B,2);E=IteratedQuadraticAlgebra(K,decode(lit['s_square'],K));F=IteratedQuadraticAlgebra(E,decode(lit['f_square'],E));W=[decode(v,F)for v in raw['W']];R=[[decode(v,F)for v in row]for row in raw['R']];C,P=compact_recovery({'B':B,'K':K,'F':F,'W':W,'R':R});print('RAW_P_ETA_COMPONENT',bool(P.b),'Y_COMPONENTS',bool(P.a.b),bool(P.b.b),time.monotonic()-st,flush=True)
factors=['u^2-6*u+1','u^2+6*u+1','u^2-34*u+1','u^2+34*u+1','u^4-120*u^3+270*u^2-120*u+1']
def vanishes(v,g):
 if isinstance(v,GaussianMultivariateFraction):
  assert leafpoly(v.den).gcd(g).degree()==0
  return not leafpoly(v.real)%g and not leafpoly(v.imag)%g
 return vanishes(v.a,g)and vanishes(v.b,g)
record={'raw_P':encode(P),'raw_P_eta_component_nonzero':bool(P.b),'root_tests':{}}
for s in factors:
 g=qqpoly(s);tests={};v=P
 for power in [1,2,4]:
  v=P**power;tests[str(power)]=vanishes(v,g)
 record['root_tests'][s]=tests;print('EXACT_P_POWER_RESIDUE',s,tests,time.monotonic()-st,flush=True)
record['status']='PASS_EXACT_RAW_P_BOUNDARY_POWER_RESIDUES';record['seconds']=time.monotonic()-st;Path('work/5084_third_raw_principal_P_boundary_structure.json').write_text(json.dumps(record,indent=2)+'\n')
