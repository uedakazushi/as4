from pathlib import Path
import json,gzip,sys,time
sys.path.insert(0,str(Path('code').resolve()))
import sympy as S
from flint import fmpq_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
from first_I_resonant_third_degree2_Koszul import decode,encode
from first_I_resonant_third_degree40_open import complete_norm,leafpoly,qqpoly
st=time.monotonic();d=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_uniform_Koszul_literals.json.gz','rt'));B=GaussianMultivariateFunctionField(S.Symbol('u'));K=IteratedQuadraticAlgebra(B,2);E=IteratedQuadraticAlgebra(K,decode(d['s_square'],K));F=IteratedQuadraticAlgebra(E,decode(d['f_square'],E));Q=IteratedQuadraticAlgebra(F,decode(d['aux_square'],F));v=Q.square
print('AUX_ETA_COMPONENT',bool(v.b),'Y_a',bool(v.a.b),'Y_b',bool(v.b.b),flush=True)
def stats(v):
 if isinstance(v,GaussianMultivariateFraction):return {'num_degrees':[leafpoly(v.real).degree(),leafpoly(v.imag).degree()],'den':str(v.den)}
 return[stats(v.a),stats(v.b)]
print('AUX_RADICAND_STATS',json.dumps(stats(v)),flush=True)
points=[[decode(v,Q)for v in row]for row in d['four_cycle_points']];out={};g1=qqpoly('2*u^2-20*u+1');g2=qqpoly('u^2-20*u+2')
def denoms(v):
 if isinstance(v,GaussianMultivariateFraction):yield leafpoly(v.den)
 else:yield from denoms(v.a);yield from denoms(v.b)
for j,row in enumerate(points):
 q=row[0]+2*row[1]+3*row[2]+5*row[3];new=[]
 for k,v in enumerate(row):
  w=v/q;assert w*q==v;new.append(w);print('PROJECTIVE_POINT_NORMALIZED',j,k,time.monotonic()-st,flush=True)
 a,b=complete_norm(q);out[str(j)]={'point':list(map(encode,new)),'scale_norm_numerator':str(a),'scale_norm_denominator':str(b),'denominator_poles_g1':any(p.gcd(g1).degree()>0 for v in new for p in denoms(v)),'denominator_poles_g2':any(p.gcd(g2).degree()>0 for v in new for p in denoms(v))};Path('work/5062_third_normalized_fourcycle_points.json').write_text(json.dumps(out,indent=2)+'\n');print('NORMALIZED_POINT_POLES',j,out[str(j)]['denominator_poles_g1'],out[str(j)]['denominator_poles_g2'],time.monotonic()-st,flush=True)
print('PASS_EXACT_FOUR_POINT_PROJECTIVE_NORMALIZATION',time.monotonic()-st,flush=True)
