"""General parent source via four actual tensor coefficients, augmented solve.

Distinct from legacy Cfree phase solving. Returned coordinates retain
native100degree/40000bit/100000terms/1mproducts;120s/600s/2GiB.
All48 original parent and all16 projection identities must be exact.
Closed rank/pole coverage and Q/P exclusion remain separate obligations.
"""
import json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode,primitive
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=json.load(open(ROOT/'work/first_I_diagonal_generic_parent_regular_tensor_source.json'));K=Field(*map(sp.Symbol,r['parameters']));z,o=K.zero,K.one
 def dec(c):
  p=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(c['real']),p(c['imag']),p(c['den'])))
 M=[[dec(c)for c in row]for row in r['actual_parent_matrix']];R=[[dec(c)for c in row]for row in r['actual_tensor_projections']];p=1009;vals=[2,3,3,5,2]
 def sample(c):
  pp=lambda a:sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*__import__('math').prod(pow(v,int(e),p)for v,e in zip(vals,m))for m,v in a.to_dict().items())%p
  den=pp(c.den);assert den;return(pp(c.real)+469*pp(c.imag))*pow(den,-1,p)%p
 RR,rk=nmod_mat([[sample(c)for c in row]for row in M],p).rref();assert rk==8;T,tr=nmod_mat([[sample(M[i][j])for i in range(12)]for j in range(12)],p).rref();assert tr==8;ms=[next(j for j in range(12)if T[i,j])for i in range(8)];rows=[M[j]for j in ms];rs=[];rank=8
 for j,row in enumerate(R):
  ar=int(nmod_mat([[sample(c)for c in rr]for rr in rows+[row]],p).rank())
  if ar>rank:rows.append(row);rs.append(j);rank=ar
  if rank==12:break
 assert rank==12 and len(rs)==4;A=[primitive({j:c for j,c in enumerate(row+([z]*4 if i<8 else[K(int(h==i-8))for h in range(4)]))if c},K)[0]for i,row in enumerate(rows)];pivs=[]
 def score(c):return(len(c.real.to_dict())+len(c.imag.to_dict()),max(c.real.degrees()+c.imag.degrees()+c.den.degrees()))
 for k in range(12):
  _,i,col=min((score(c),i,j)for i in range(k,12)for j,c in A[i].items()if j<12 and j not in pivs and c);A[k],A[i]=A[i],A[k];pivs.append(col);a=A[k][col]
  for i in range(k+1,12):
   b=A[i].get(col,z)
   if b:
    rr={j:a*A[i].get(j,z)-b*A[k].get(j,z)for j in A[i].keys()|A[k].keys()};A[i]=primitive({j:c for j,c in rr.items()if c},K)[0]
  print('GENERIC_PARENT_ACTUAL_TENSOR_KERNEL_FORWARD',k,'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True)
 B=[[z]*4 for j in range(12)]
 for k in range(11,-1,-1):
  col=pivs[k]
  for h in range(4):B[col][h]=(A[k].get(12+h,z)-sum((c*B[j][h]for j,c in A[k].items()if j<12 and j!=col),z))/A[k][col]
 assert all(not sum((M[i][j]*B[j][h]for j in range(12)),z)for i in range(12)for h in range(4));assert all(sum((R[rs[i]][j]*B[j][h]for j in range(12)),z)==int(i==h)for i in range(4)for h in range(4));out={'status':'EXACT_GENERAL_PARENT_FOUR_ACTUAL_TENSOR_SOURCE_ON_EXPLICIT_AUGMENTED_MINOR_OPEN','parameters':r['parameters'],'actual_selected_parent_matrix_rows':ms,'actual_selected_tensor_projection_rows':rs,'actual_selected_tensor_projection_labels':[r['actual_tensor_projection_labels'][j]for j in rs],'actual_C_phase_from_four_tensor_coefficients':[[encode(c)for c in row]for row in B],'all48_actual_parent_kernel_entries_exact_zero':True,'all16_actual_tensor_projection_left_inverse_entries_exact_identity':True,'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_generic_parent_four_tensor_kernel.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run()
