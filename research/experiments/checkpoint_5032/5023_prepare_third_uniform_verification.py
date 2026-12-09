from pathlib import Path
s=Path('work/5018_third_component_degree2_filtration.py').read_text();start=s.index('def scalar(c):');end=s.index('def encode(v):',start);body=s[start:end];body=body.replace("p=1009;",'p=1009;')
# Check input witnesses against the fresh original multiplication rather than rediscovering expensive null spaces.
a=body.index('for point_index in [0,1]:');b=body.index('for label,triple',a)
body=body[:a]+'''for point_index in [0,1]:
 L=[[decode(v,Q)for v in row]for row in literals['fixed_left_kernels'][str(point_index)]];assert len(L)==3
 for row in L:
  for v in pointmaps[point_index]:assert not sum((a*b for a,b in zip(row,v)),Q.zero)
 fixedkernels[point_index]=L
lambdas={int(k):[decode(v,Q)for v in row]for k,row in literals['pair_left_kernels'].items()}
for label,lam in lambdas.items():
 for idx in ref['ideal_point_subsets'][str(label)]:
  for v in pointmaps[idx]:assert not sum((a*b for a,b in zip(lam,v)),Q.zero),('PAIR_RANK5_UPPER',label,idx)
 print('EXACT_PAIR_DEGREE2_RANK_UPPER5',label,time.monotonic()-st,flush=True)
'''+body[b:]
body+='return {\'all_four_pair_rank_upper_bounds_verified_exactly\':True,\'all11_colon_linear_generator_containments_verified_exactly\':True,\'seconds\':time.monotonic()-st}\n'
header='''"""Degree-two exact identities and positive all-conjugate minor witnesses."""
from pathlib import Path
import json,time,itertools
import sympy as S
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from finite_split_fiber_product import Product
from exact_etale_matrix_inverse import division_free_inverse_rows
from first_I_resonant_third_rational_model import construct_third_model

def decode(v,F):
 if isinstance(F,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(F,fmpq_mpoly(v['real'],F.context),fmpq_mpoly(v['imag'],F.context),fmpq_mpoly(v['den'],F.context))
 return NativeQuadraticFraction(F,decode(v[0],F.base),decode(v[1],F.base))

def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return[encode(v.a),encode(v.b)]
'''
helper=header+'\ndef verify_exact_degree2(R,points,Q,literals,ref):\n st=time.monotonic();p=1009;at,im,roots=8,469,[439,180,451,489];F=Q.base;RQ=[[Q(v)for v in row]for row in R]\n'+''.join(' '+line+'\n'for line in body.splitlines())
# The finite positive replay uses a prescribed complete fiber and all 32 formal embeddings.
s=Path('work/5020_third_component_full_norm_rank_witnesses.py').read_text();a=s.index('def parse(v):');b=s.index('for ob in json.load',a);utilities=s[a:b];a=s.index('for ob in json.load',a);loop=s[a:];loop=loop.replace("for ob in json.load(open('work/5008_third_point_interpolation_samples.json'))['samples']:","for ob in [{'u':expected['u_root']}]:")
loop=loop.replace("Path('work/5020_third_component_full_norm_rank_witnesses_verified.json').write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],at,len(witness),time.monotonic()-st,flush=True);break", "assert witness==expected['witnesses'] and emb==[tuple(v)for v in expected['all_base16_embeddings']] and list(sq.v)==expected['aux_discriminant_values'];report['radicand_unit_norms']={name:norm(Q(P.vec([ev(v,at,im,list(e[:depth]))for im,*e in emb])))for name,v,depth in [('Y',sqS,1),('eta',sqF,2),('aux',sqQ,3)]};assert all(report['radicand_unit_norms'].values());print(report['status'],at,len(witness),time.monotonic()-st,flush=True);return report")
helper+='\ndef verify_positive_units(src,pd,kd,ref,expected):\n st=time.monotonic();p=expected[\'prime\'];assert S.isprime(p)and p%8==1;ctx=fmpq_mpoly_ctx.get((\'u\',))\n'+''.join(' '+line+'\n'for line in (utilities+loop).splitlines())
Path('code/first_I_resonant_third_degree2_Koszul.py').write_text(helper)
print('GENERATED_DEGREE2_AND_POSITIVE_REPLAY_HELPER')
