"""Factored actual eight-minor gate via primitive row operations.

Replaces the stopped (>100000terms) unfactored Bareiss method. Every
primitive row equality is exact; retain factors rather than expanding
their determinant product. Native100/40000bit/100000terms/1mproducts;
integerclearing24000/40000bit;120s/600s/2GiB.
"""
import json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode,primitive
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=json.load(open(ROOT/'work/first_I_diagonal_generic_parent_regular_tensor_source.json'));kr=json.load(open(ROOT/'work/first_I_diagonal_generic_parent_four_tensor_kernel.json'));K=Field(*map(sp.Symbol,r['parameters']));z,o=K.zero,K.one
 def dec(c):
  p=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(c['real']),p(c['imag']),p(c['den'])))
 M=[[dec(c)for c in row]for row in r['actual_parent_matrix']];p=1009;vals=[2,3,3,5,2]
 def ev(c):
  pp=lambda q:sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*__import__('math').prod(pow(v,int(e),p)for v,e in zip(vals,m))for m,v in q.to_dict().items())%p
  den=pp(c.den);assert den;return(pp(c.real)+469*pp(c.imag))*pow(den,-1,p)%p
 rows=kr['actual_selected_parent_matrix_rows'];RR,rk=nmod_mat([[ev(c)for c in M[i]]for i in rows],p).rref();assert rk==8;cols=[next(j for j in range(12)if RR[i,j])for i in range(8)];A=[];sc=[]
 for i in rows:
  row,scale=primitive({j:M[i][cols[j]]for j in range(8)if M[i][cols[j]]},K);A.append(row);sc.append(encode(scale))
 pivs=[];elim=[];pivsc=[];sign=1
 def score(c):return(len(c.real.to_dict())+len(c.imag.to_dict()),max(c.real.degrees()+c.imag.degrees()+c.den.degrees()))
 for k in range(8):
  _,i,col=min((score(c),i,j)for i in range(k,8)for j,c in A[i].items()if j not in pivs and c)
  if i!=k:A[k],A[i]=A[i],A[k];sign=-sign
  swapped_from=i;pivs.append(col);a=A[k][col];pivsc.append(encode(a));updates=[]
  for i in range(k+1,8):
   b=A[i].get(col,z)
   if b:
    raw={j:a*A[i].get(j,z)-b*A[k].get(j,z)for j in A[i].keys()|A[k].keys()};raw={j:c for j,c in raw.items()if c};nr,scale=primitive(raw,K);assert all(raw[j]==scale*nr[j]for j in raw);A[i]=nr;updates.append({'row':i,'row_primitive_scale':encode(scale)})
  elim.append({'pivot_row':k,'pivot_column':col,'row_swap_from':swapped_from,'cross_pivot_scalar':encode(a),'cross_then_primitive_updates':updates});print('GENERAL_PARENT_PRIMITIVE_ACTUAL8MINOR',k,'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True)
 sign*=(-1)**sum(pivs[i]>pivs[j]for i in range(8)for j in range(i+1,8));out={'status':'EXACT_FACTORED_ACTUAL8_PARENT_MINOR_AND_EXPLICIT_PRIMITIVE_RANK_GATE','parameters':r['parameters'],'actual_minor_rows':rows,'actual_minor_columns':cols,'actual_minor_factorization_sign':sign,'initial_original_to_primitive_row_scales':sc,'exact_cross_elimination_then_primitive_records':elim,'final_diagonal_pivot_scalars':pivsc,'actual_minor_product_formula':'sign*product(initial_row_scales)*product(update_row_scale/pivot_scalar per updatedrow)*product(final_diagonal_pivots). No determinant-product expansion is used.','sufficient_closed_rank8_gate':'Every numerator and denominator of each recorded nonzero primitive scale and diagonal/cross pivot is nonzero;this is an explicit nonempty parameter open. Combined with fourtensor reconstruction denominator gate,it gives full original parent-kernel coverage. No global rank8 or closed exception exclusion is asserted.','all_primitive_row_identities_freshly_remultiplied_exact':True,'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_generic_parent_primitive_rank_gate.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run()
