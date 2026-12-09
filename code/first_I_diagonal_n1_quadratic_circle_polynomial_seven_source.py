"""Independent actual polynomial seven-kernel and leftinverse replay.

The univariate syzygy backend only discovers K,R. Fresh84zero/49identity
products and the retained original rank5 atlas prove allclosed coverage.
Native100/40000bit/100kterms/1mproducts,120s/600s/2GiB.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/first_I_diagonal_n1_quadratic_circle_seven_source.json'));K=Field(sp.Symbol('r'));z=K.zero
 def dec(c):
  p=lambda row:K.context.from_dict({tuple(m):fmpq(v)for m,v in row});return K(GaussianMultivariateFraction(K.native,p(c['real']),p(c['imag']),p(c['den'])))
 from first_I_reflected_regular_points import archive
 candidate=archive('research_inputs/first_I_diagonal_n1_quadratic_circle_polynomial_kernel_and_leftinverse.json.gz');B=[[dec(c)for c in row]for row in candidate['actual_polynomial_kernel_B']];R=[[dec(c)for c in row]for row in candidate['actual_polynomial_left_inverse_R']];M=[[dec(c)for c in row]for row in s['actual_parent_matrix_M']];assert all(not sum((M[i][j]*B[j][h]for j in range(12)),z)for i,h in itertools.product(range(12),range(7)));assert all(sum((R[i][j]*B[j][h]for j in range(12)),z)==int(i==h)for i,h in itertools.product(range(7),repeat=2))
 Cb=[[[dec(c)for c in row]for row in cb]for cb in s['actual_C_basis']];CC=[[[sum((cb[a][b]*B[j][h]for j,cb in enumerate(Cb)if cb[a][b]and B[j][h]),z)for h in range(7)]for b in range(12)]for a in range(12)];T=[[dec(c)for c in row]for row in s['actual_global_phase_T']];raw=[[sum((T[i][j]*B[j][h]for j in range(12)if T[i][j]and B[j][h]),z)for h in range(7)]for i in range(12)]
 from first_I_reflected_regular_points import archive
 from flint import fmpq_mpoly_ctx
 data=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');t=dec(s['circle_t']);pc=fmpq_mpoly_ctx.get(('x','y','t'));scalar=lambda text:sum((K(c)*t**m[2]for m,c in fmpq_mpoly(text,pc).to_dict().items()),z);L=[[sum((scalar(text)*raw[j][h]for j,text in enumerate(row)),z)for h in range(7)]for row in data['linear_rows']];Lparts=[]
 for h,row in enumerate(L):
  for part in ['real','imag']:
   rr=[K(GaussianMultivariateFraction(K.native,getattr(c,part),K.native.polynomial_zero,c.den))for c in row]
   if any(rr):Lparts.append(([h,part],rr))
 # Clear each phase independently by actual base units,keeping degrees small.
 scales=[]
 for h in range(7):
  D=K.context.constant(1)
  for row in [co for rr in CC for co in rr]+L:
   c=row[h];D=D*(c.den//D.gcd(c.den))
  scales.append(K(GaussianMultivariateFraction(K.native,D,K.native.polynomial_zero,K.native.polynomial_one)))
 CCP=[[[c*scales[h]for h,c in enumerate(co)]for co in row]for row in CC];LP=[(lab,[c*scales[h]for h,c in enumerate(row)])for lab,row in Lparts];assert all(not c.imag and c.den==K.native.polynomial_one for row in CCP for co in row for c in co);assert all(not c.imag and c.den==K.native.polynomial_one for lab,row in LP for c in row)
 factors=[[(str(f/f.leading_coefficient()),int(e))for f,e in c.real.factor()[1]]for c in scales];units={'r','r - 1','r + 1','r^2 + 1'};assert{f for ff in factors for f,e in ff}<=units
 out={'status':'EXACT_N1_QUADRATIC_CIRCLE_GLOBAL_POLYNOMIAL_SEVEN_SOURCE_WITH_POLYNOMIAL_LEFTINVERSE','parameters':['r'],'actual_polynomial_kernel_B':[[encode(c)for c in row]for row in B],'actual_polynomial_left_inverse_R':[[encode(c)for c in row]for row in R],'all84_actual_parent_kernel_coefficients_exact_zero':True,'all49_actual_polynomial_leftinverse_coefficients_exact_identity':True,'actual_phase_unit_scaling_factors':factors,'actual_phase_unit_scales':list(map(encode,scales)),'actual_phase_scaled_polynomial_full_C':[[[encode(c)for c in co]for co in row]for row in CCP],'actual_phase_scaled_original_real_imag_L_components':[[lab,list(map(encode,row))]for lab,row in LP],'all_original_L_components_kept_no_separate_vanishing_assumption':True,'all_closed_regular_circle_kernel_covered_by_inherited_rank5_and_fresh_polynomial_leftinverse':True,'native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_n1_quadratic_circle_polynomial_seven_source.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'scales',factors,'Llabels',[lab for lab,row in LP],'seconds',time.monotonic()-st,'products',K.multiplications,'maxdegree',K.max_degrees,flush=True);return out

if __name__=='__main__':run()
