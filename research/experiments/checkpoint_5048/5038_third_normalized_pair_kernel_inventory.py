from pathlib import Path
import sys,json,gzip,time
sys.path.insert(0,str(Path('code').resolve()))
import sympy as S
from flint import fmpq_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_third_degree2_Koszul import decode,encode
st=time.monotonic();lit=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_uniform_Koszul_literals.json.gz','rt'))
B=GaussianMultivariateFunctionField(S.Symbol('u'));K=IteratedQuadraticAlgebra(B,2);E=IteratedQuadraticAlgebra(K,decode(lit['s_square'],K));F=IteratedQuadraticAlgebra(E,decode(lit['f_square'],E));Q=IteratedQuadraticAlgebra(F,decode(lit['aux_square'],F))
prior=json.load(open('research/experiments/checkpoint_5032/5031_third_pair_projectively_normalized_kernels.json'));rows=dict(prior['pair_left_kernels']);norms={};denoms={}
def leaves(v):
 if isinstance(v,GaussianMultivariateFraction):yield v
 else:yield from leaves(v.a);yield from leaves(v.b)
def polynomial(pp):
 d=pp.to_dict();return fmpq_poly([d.get((i,),0) for i in range(max((k[0] for k in d),default=0)+1)])
def factors(pp):
 p=polynomial(pp);return {'degree':p.degree(),'factors':[[str(q),e]for q,e in p.factor()[1]]}
for label in ['8','10','13','15']:
 old=[decode(v,Q)for v in lit['pair_left_kernels'][label]];pivot=old[0];new=[]
 for j,v in enumerate(old):
  w=decode(rows[label][j],Q) if label in rows else v/pivot
  assert w*pivot==v;new.append(w)
  for leaf in leaves(w):denoms[str(leaf.den)]=leaf.den
 print('NORMALIZED_EXACT',label,len(json.dumps(list(map(encode,new)))),time.monotonic()-st,flush=True)
 rows[label]=list(map(encode,new));n=full_norm(pivot);nr=n.real*n.real+n.imag*n.imag;nd=n.den*n.den;g=nr.gcd(nd);nr=nr//g;nd=nd//g;norms[label]={'real':str(nr),'den':str(nd),'numerator_factorization':factors(nr),'denominator_factorization':factors(nd)};print('PIVOT_NORM_FACTORED',label,norms[label]['numerator_factorization']['degree'],time.monotonic()-st,flush=True)
 Path('work/5038_third_normalized_pair_kernel_inventory.json').write_text(json.dumps({'status':'WIP_NORMALIZATION_EXACT','pair_left_kernels':rows,'pivot_full_norms':norms,'denominator_count':len(denoms),'seconds':time.monotonic()-st},indent=2)+'\n')
factored={s:factors(p)for s,p in denoms.items()};out={'status':'PASS_EXACT_NORMALIZATION_AND_DENOMINATOR_INVENTORY','pair_left_kernels':rows,'pivot_full_norms':norms,'denominator_factorizations':factored,'seconds':time.monotonic()-st};Path('work/5038_third_normalized_pair_kernel_inventory.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],len(denoms),time.monotonic()-st,flush=True)
