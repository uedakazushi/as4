"""Single-target backsub over the quadratic K field;56 replay pending.

Scalar1600degree/250000bit;100000terms/1mproducts;120s/600s/2GiB.
"""
import json,resource,signal,time
import sympy as sp
from flint import fmpq
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFunctionField,NativeQuadraticFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=json.load(open(ROOT/'work/first_I_diagonal_minus_i_K_curve_forward_P_triangle_WIP.json'));B=ScalarField(sp.Symbol('u'))
 def base(q):
  p=lambda a:B.context.from_dict({tuple(m):fmpq(v)for m,v in a});return B(GaussianMultivariateFraction(B.native,p(q['real']),p(q['imag']),p(q['den']),False))
 F=NativeQuadraticFunctionField(B,base(r['base_square']));z,o=F.zero,F.one
 def dec(q):return NativeQuadraticFraction(F,base(q[0]),base(q[1]))
 A=[{int(j):dec(c)for j,c in row}for row in r['upper_triangle']];rank=len(A);assert rank==49;sol=[z]*rank
 for k in range(rank-1,-1,-1):
  assert A[k].get(k,z);sol[k]=(A[k].get(rank,z)-sum((v*sol[j]for j,v in A[k].items()if k<j<rank and sol[j]),z))/A[k][k]
  if k%8==0:print('K_CURVE_P_BACKSUB',k,'seconds',time.monotonic()-st,'scalar',B.max_degrees,'products',B.multiplications,flush=True)
 weights=[z]*rank
 for i in range(rank):weights[r['small_pivot_variable_order'][i]]=sol[i]
 scales=list(map(base,r['primitive_Q_scalars']));TP=[[z]*6 for j in range(15)];labels=r['selected_primitive_Q_times_variable_labels'];assert len({tuple(q)for q in labels})==rank
 for c,(j,h)in zip(weights,labels):TP[j][h]=c/scales[j]
 out={'status':'EXACT_K_CURVE_POSITIVE_P_WEIGHTS_WIP_AWAITING56_ORIGINAL_REPLAY','parameters':['u'],'base_square':r['base_square'],'positive_original_Q_times_six_variables':[[encode(c)for c in row]for row in TP],'scalar_max_degree':B.max_degrees,'scalar_products':B.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_minus_i_K_curve_P_weights_WIP.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'scalar',B.max_degrees,'products',B.multiplications,flush=True);return out


if __name__=='__main__':run()
