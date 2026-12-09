"""Actual six-coefficient projection R with R*B=I on the entire marker base.

Formal coefficient projections define rational linear maps over QQ(i);
no real-parameter assumption. Native100degree/40000bit/100000terms/
1mproducts;120s/600s/2GiB.
"""
import itertools,json,resource,signal,time,sys
import sympy as sp
from flint import fmpq
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run(branch='quadratic'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=json.load(open(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_regular_source.json'));fr=json.load(open(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_tensor_frame.json'));K=Field(*sp.symbols(' '.join(src['parameters'])));z,o=K.zero,K.one
 def dec(q):
  p=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(q['real']),p(q['imag']),p(q['den'])))
 F=[[dec(q)for q in row]for row in src['actual_descended_frame']];Cb=[[[dec(q)for q in row]for row in C]for C in src['actual_C_coefficient_basis']];H=[[dec(q)for q in row]for row in src['actual_descended_dual_GL4']];B=[[dec(q)for q in row]for row in fr['actual_C_phase_from_six_tensor_coefficients']];FH=[[sum((H[a][u]*H[b][v]*F[4*u+v][j]for u,v in itertools.product(range(4),repeat=2)if H[a][u]and H[b][v]and F[4*u+v][j]),z)for j in range(12)]for a,b in itertools.product(range(4),repeat=2)];R=[]
 for word,part in fr['actual_selected_tensor_coefficient_labels']:
  a,b,c,d=word;rr=[]
  for C in Cb:
   q=sum((FH[4*a+b][i]*C[i][j]*FH[4*c+d][j]for i,j in itertools.product(range(12),repeat=2)if FH[4*a+b][i]and C[i][j]and FH[4*c+d][j]),z);rr.append(K(GaussianMultivariateFraction(K.native,q.real if part=='real-coefficient'else q.imag,K.native.polynomial_zero,q.den)))
  R.append(rr)
 assert all(sum((R[i][j]*B[j][h]for j in range(12)),z)==int(i==h)for i in range(6)for h in range(6));out={'status':'EXACT_ACTUAL_TENSOR_COEFFICIENT_PROJECTION_GIVES_GLOBAL_SIX_PHASE_LEFT_INVERSE','branch':branch,'parameters':src['parameters'],'actual_six_tensor_projection_from_original_C_phase':[[encode(q)for q in row]for row in R],'all36_actual_projection_times_B_entries_exact_identity':True,'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_tensor_projection.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],branch,'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'quadratic')
