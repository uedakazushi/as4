"""Single-target back substitution of the saved forward coefficient triangle.

Only48selectedequations;independent56original-coefficientreplay stillrequired.
Scalar1600degree/250000bit/100000terms/1mproducts;120s/600s/2GiB.
"""
import json,resource,signal,time,sys
import sympy as sp
from flint import fmpq
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run(branch='linear'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=json.load(open(ROOT/f'work/first_I_diagonal_minus_i_marker_curve_{branch}_forward_P_triangle_WIP.json'));K=ScalarField(*map(sp.Symbol,r['parameters']));z,o=K.zero,K.one
 def dec(q):
  p=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(q['real']),p(q['imag']),p(q['den']),False))
 A=[{int(j):dec(q)for j,q in row}for row in r['upper_triangle']];rank=len(A);assert rank>0;sol=[z]*rank
 for k in range(rank-1,-1,-1):
  assert A[k].get(k,z);sol[k]=(A[k].get(rank,z)-sum((v*sol[j]for j,v in A[k].items()if k<j<rank and sol[j]),z))/A[k][k]
  if k%8==0:print('MINUS_I_MARKER_TARGET_BACKSUB',branch,k,'seconds',time.monotonic()-st,'scalar',K.max_degrees,'products',K.multiplications,flush=True)
 weights=[z]*rank
 for i in range(rank):weights[r['small_pivot_variable_order'][i]]=sol[i]
 scales=list(map(dec,r['primitive_Q_scalars']));TP=[[z]*6 for j in range(15)];labels=r['selected_primitive_Q_times_variable_labels'];assert len({tuple(q)for q in labels})==rank
 for co,(j,h)in zip(weights,labels):TP[j][h]=co/scales[j]
 out={'status':'EXACT_TARGET_BACKSUB_COEFFICIENTS_WIP_AWAITING56_ORIGINAL_INTEGER_REMULTIPLICATIONS','branch':branch,'parameters':r['parameters'],'positive_original_Q_times_six_variables':[[encode(q)for q in row]for row in TP],'actual_main_P':r['actual_main_P'],'scalar_max_degree':K.max_degrees,'scalar_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/f'work/first_I_diagonal_minus_i_marker_curve_{branch}_P_weights_WIP.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],branch,'seconds',time.monotonic()-st,'scalar',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'linear')
