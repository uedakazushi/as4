"""Primitive six-phase original parent kernel in regular (n,u)/(h,u).

Returned actual source coordinates keep100degree/40000bit/100000terms/
1mproducts;120s/600s/2GiB. Closed rank-minor coverage is a separate proof.
"""
import json,resource,signal,time,sys
import sympy as sp
from flint import fmpq
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode,primitive
from first_I_reflected_regular_points import ROOT


def run(branch='quadratic'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=json.load(open(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_regular_source.json'));K=Field(*sp.symbols(' '.join(r['parameters'])));z,o=K.zero,K.one
 def dec(q):
  p=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(q['real']),p(q['imag']),p(q['den'])))
 M=[[dec(q)for q in row]for row in r['parent_matrix']];A=[primitive({j:c for j,c in enumerate(row)if c},K)[0]for row in M];pivs=[];rowlabels=list(range(12));chosen=[]
 def score(c):return(len(c.real.to_dict())+len(c.imag.to_dict()),max(c.real.degrees()+c.imag.degrees()))
 for k in range(12):
  avail=[(score(c),i,j)for i in range(k,12)for j,c in A[i].items()if j not in pivs and c]
  if not avail:break
  _,i,col=min(avail);A[k],A[i]=A[i],A[k];rowlabels[k],rowlabels[i]=rowlabels[i],rowlabels[k];pivs.append(col);chosen.append(rowlabels[k]);a=A[k][col]
  for i in range(k+1,12):
   b=A[i].get(col,z)
   if b:
    rr={j:a*A[i].get(j,z)-b*A[k].get(j,z)for j in A[i].keys()|A[k].keys()};A[i]=primitive({j:c for j,c in rr.items()if c},K)[0]if any(rr.values())else{}
  print('MINUS_I_MARKER_KERNEL_FORWARD',branch,k,'seconds',time.monotonic()-st,'native',K.max_degrees,flush=True)
 rank=len(pivs);assert rank==6;free=[j for j in range(12)if j not in pivs];B=[[K(int(i==j))for j in free]for i in range(12)]
 for k in range(rank-1,-1,-1):
  col=pivs[k]
  for h in range(6):B[col][h]=-sum((c*B[j][h]for j,c in A[k].items()if j!=col),z)/A[k][col]
 assert all(not sum((M[i][j]*B[j][h]for j in range(12)),z)for i in range(12)for h in range(6));out={'status':'EXACT_ORIGINAL_SIX_PHASE_MARKER_PARENT_KERNEL_GENERIC_RANK_MINOR_COVERAGE_PENDING','branch':branch,'parameters':r['parameters'],'actual_parent_minor_rows':chosen,'actual_parent_minor_columns':pivs,'parent_kernel_free_columns':free,'actual_C_phase_from_six_phase':[[encode(c)for c in row]for row in B],'all72_original_parent_kernel_components_exact_zero':True,'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_six_phase_kernel.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],branch,'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'quadratic')
