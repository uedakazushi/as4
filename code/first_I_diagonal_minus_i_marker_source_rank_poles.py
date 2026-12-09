"""Actual marker parent6minor and all final six-tensor coordinate poles.

Scalar proof1600degree/250000bit/100000terms/1mproducts;120s/600s/2GiB.
No factor is treated as a unit until matched to the declared source base.
"""
import functools,json,resource,signal,time,sys
import sympy as sp
from flint import fmpq
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run(branch='quadratic'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=json.load(open(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_regular_source.json'));ker=json.load(open(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_six_phase_kernel.json'));fr=json.load(open(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_tensor_frame.json'));K=ScalarField(*sp.symbols(' '.join(src['parameters'])));z,o=K.zero,K.one
 def dec(q):
  p=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(q['real']),p(q['imag']),p(q['den'])))
 M=[[dec(q)for q in row]for row in src['parent_matrix']];rows=ker['actual_parent_minor_rows'];cols=ker['actual_parent_minor_columns']
 @functools.cache
 def det(k,js):
  if not js:return o
  return sum((K((-1)**j)*M[rows[k]][cols[c]]*det(k+1,js[:j]+js[j+1:])for j,c in enumerate(js)if M[rows[k]][cols[c]]),z)
 D=det(0,tuple(range(6)));assert D and not D.imag;factor=lambda q:[(str(a/a.leading_coefficient()),int(e))for a,e in q.factor()[1]];poles={}
 for label in['actual_C_phase_from_six_tensor_coefficients','original_global_phase_from_six_tensor_coefficients','actual_main_P']:
  L=K.context.constant(1)
  def walk(v):
   nonlocal L
   if isinstance(v,dict)and set(v)=={'real','imag','den'}:
    pp=K.context.from_dict({tuple(m):fmpq(c)for m,c in v['den']});L=L*(pp//L.gcd(pp));assert all(d<=24000 for d in L.degrees())and len(L.to_dict())<=100000;assert all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for c in L.to_dict().values())
   elif isinstance(v,list):
    for a in v:walk(a)
  walk(fr[label]);poles[label]=factor(L)
 out={'status':'EXACT_MARKER_ACTUAL_PARENT_MINOR_AND_FINAL_ENDPOINT_POLES_AUDIT','branch':branch,'parameters':src['parameters'],'actual_parent6minor_rows':rows,'actual_parent6minor_columns':cols,'actual_parent6minor':encode(D),'actual_minor_numerator_factors':factor(D.real),'actual_minor_denominator_factors':factor(D.den),'actual_final_endpoint_denominator_factors':poles,'scalar_max_degree':K.max_degrees,'scalar_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_rank_poles.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],branch,'seconds',time.monotonic()-st,'minor_num',out['actual_minor_numerator_factors'],'minor_den',out['actual_minor_denominator_factors'],'endpoint_poles',poles,flush=True);return out


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'quadratic')
