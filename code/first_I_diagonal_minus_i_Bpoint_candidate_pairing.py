"""Actual Bv pairing at the unique Q-forced Bpoint parent phase candidate.

Native100degree/40000bit/100000terms/1mproducts;120s/600s/2GiB.
This only computes exact tensors; the positive Q forcing is checked separately.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));K=Field(*sp.symbols('n s'));n,s=[K(a)for a in K.parameters];z,o=K.zero,K.one;r=json.load(open(ROOT/'work/first_I_diagonal_minus_i_parent_Bpoint_four_phase_source.json'));d=json.load(open(ROOT/'work/first_I_diagonal_full_original_J_descended_source.json'));cr=json.load(open(ROOT/'work/first_I_diagonal_full_original_C_coefficient_frame.json'))
 def dec(q):
  p=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(q['real']),p(q['imag']),p(q['den'])))
 ys=[o,n*s*(s*s-4),z,-n*(s*s-2)];B=[[dec(q)for q in row]for row in r['parent_kernel_basis']];phi=[sum((row[j]*ys[j]for j in range(4)),z)for row in B];Cb=[[[dec(q)for q in row]for row in C]for C in cr['new_C_basis']];C=[[sum((Cb[j][a][b]*phi[j]for j in range(12)),z)for b in range(12)]for a in range(12)];F=[[dec(q)for q in row]for row in d['actual_descended_frame']];v=[z,s-2,z,o];fv=[[sum((v[a]*F[4*a+b][j]for a in range(4)),z)for j in range(12)]for b in range(4)];Bv=[[sum((fv[a][i]*C[i][j]*fv[b][j]for i,j in itertools.product(range(12),repeat=2)if fv[a][i]and C[i][j]and fv[b][j]),z)for b in range(4)]for a in range(4)];vm=[z,s-2,z,-o];fm=[[sum((vm[a]*F[4*a+b][j]for a in range(4)),z)for j in range(12)]for b in range(4)];Bm=[[sum((fm[a][i]*C[i][j]*fm[b][j]for i,j in itertools.product(range(12),repeat=2)if fm[a][i]and C[i][j]and fm[b][j]),z)for b in range(4)]for a in range(4)];out={'status':'EXACT_BPOINT_Q_FORCED_CANDIDATE_ORIGINAL_NIL_PAIRING_COMPUTED','candidate_four_phase':[encode(q)for q in ys],'actual_descended_twelve_phase':[encode(q)for q in phi],'actual_Bv':[[encode(q)for q in row]for row in Bv],'all16_actual_Bv_components_exact_zero':all(not q for row in Bv for q in row),'actual_other_nil_vector':[encode(q)for q in vm],'actual_other_nil_pairing':[[encode(q)for q in row]for row in Bm],'all16_other_nil_pairing_components_exact_zero':all(not q for row in Bm for q in row),'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_minus_i_Bpoint_candidate_pairing.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'allBvzero',out['all16_actual_Bv_components_exact_zero'],'otherBzero',out['all16_other_nil_pairing_components_exact_zero'],'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run()
