"""Two n1 quadratic parents on a rational circle parameter cover.

Take h=i,u=(1-ir)/(1+ir),t=2(1-r2)/(1+r2),s=4r/(1+r2).
The other h branch is obtained by actual J. Keep the original regular
complex seven source;the real polynomial basis is verified separately.
Native100/40000bit/100kterms/1mproducts;120s/600s/2GiB.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));K=Field(sp.Symbol('r'));r=K(K.parameters[0]);z,o=K.zero,K.one;ii=K('I');u=(1-ii*r)/(1+ii*r);t=2*(1-r*r)/(1+r*r);xi=-4*ii*r/(1+r*r);assert t==u+1/u and xi==u-1/u
 g=archive('certificates/first_I_diagonal_global_cyclic_source_unit_cover_n0_n1_boundary_and_n1_plus_i_parent_AS_atlas.json.gz');old=g['fresh_n1_three_full_seven_kernels_and_unit_minors']['fresh_three_unit_source_witnesses'][1];src=archive('certificates/first_I_diagonal_general_parent_indexed_rank_open_unique_rank4_ghost_and_Punit_AS_exclusion.json.gz')['fresh_actual_regular_tensor_source'];frame=archive('certificates/first_I_diagonal_minus_i_global_regular_marker_GL4_and_all_closed_six_phase_source_atlas.json.gz')['fresh_two_global_marker_component_sources']['linear']['regular_marker_source'];up=[o]
 for unused in range(40):up.append(up[-1]*u)
 def ev(c):
  def poly(row):
   out=z
   for m,v in row:
    assert len(m)==1 or not any(m[2:]);degree=int(m[0]if len(m)==1 else m[1]);out+=K(v)*up[degree]
   return out
  return(poly(c['real'])+ii*poly(c['imag']))/poly(c['den'])
 B0=[[ev(c)for c in row]for row in old['actual_full_kernel_B']];Cb=[[[ev(c)for c in row]for row in cb]for cb in src['actual_C_basis']];assert all(not c.imag for cb in Cb for row in cb for c in row);F=[[ev(c)for c in row]for row in frame['actual_descended_frame']]
 # Exact transformed parent,normalized by its0coordinate and by the nil direction.
 e0=1+ii/u;e1=-(ii+1)/u;e2=(ii/u-1)/xi;e3=(ii+1)/(u*xi);physical_e=[o,z,e2/e0,(e3-e1/(t-2))/e0];e=[o,z,(r+1)*(r*r+1)/(4*r*(r-1)),(r*r+1)**2/(4*r*r*(r-1))];assert physical_e==e;v=[z,t-2,z,o]
 gv=[sum((((1-ii)*v[a]*e[b]-(1+ii)*e[a]*v[b])*F[4*a+b][j]for a,b in itertools.product(range(4),repeat=2)if F[4*a+b][j]),z)/ii for j in range(12)];assert all(not c.imag for c in gv);M=[[sum((cb[a][b]*gv[b]for b in range(12)if cb[a][b]and gv[b]),z)for cb in Cb]for a in range(12)];assert all(not sum((M[i][j]*B0[j][h]for j in range(12)),z)for i,h in itertools.product(range(12),range(7)))
 vscale=(1+1/u)/xi;assert [z,1-1/u,z,(1+1/u)/xi]==[vscale*c for c in v]
 assert all(not sum((v[a]*v[b]*F[4*a+b][j]for a,b in itertools.product(range(4),repeat=2)),z)for j in range(12))
 R0=[[ev(c)for c in row]for row in old['actual_projection_R']];assert all(sum((R0[i][j]*B0[j][h]for j in range(12)),z)==int(i==h)for i,h in itertools.product(range(7),repeat=2))
 T=[[ev(c)for c in row]for row in g['fresh_final_actual_C_to_original_global_phase_unit_change']['actual_global_phase_change']]
 factor=lambda pp:[(str(f/f.leading_coefficient()),int(e))for f,e in pp.factor()[1]];D=K.context.constant(1)
 for row in M+B0+R0+F+T+[co for cb in Cb for co in cb]:
  for c in row:D=D*(c.den//D.gcd(c.den))
 poles=factor(D);unitfactors=[]
 for c in [vscale,e0]:
  norm=c*c.conjugate();assert norm and not norm.imag;unitfactors.append([factor(norm.real),factor(norm.den)])
 units={'r','r - 1','r + 1','r^2 + 1'};assert{f for f,e in poles+[ff for rec in unitfactors for row in rec for ff in row]}<=units
 out={'status':'EXACT_N1_QUADRATIC_PARENT_REAL_CIRCLE_WITH_ORIGINAL_FULL_SEVEN_UNIT_SOURCE','parameters':['r'],'circle_t':encode(t),'circle_s':encode(ii*xi),'actual_u':encode(u),'actual_parent_matrix_M':[[encode(c)for c in row]for row in M],'actual_C_basis':[[[encode(c)for c in row]for row in cb]for cb in Cb],'actual_global_phase_T':[[encode(c)for c in row]for row in T],'actual_descended_frame':[[encode(c)for c in row]for row in F],'actual_original_full_seven_B':[[encode(c)for c in row]for row in B0],'actual_original_full_seven_left_inverse':[[encode(c)for c in row]for row in R0],'actual_real_nil_v':list(map(encode,v)),'actual_real_parent_e':list(map(encode,e)),'actual_nil_vector_scaling':encode(vscale),'actual_parent_normalization_scalar':encode(e0),'actual_two_normalization_scalars_norm_factors':unitfactors,'all84_actual_original_parent_kernel_coefficients_exact_zero':True,'all49_original_leftinverse_coefficients_exact_identity':True,'all12_nil_square_coefficients_exact_zero':True,'actual_all_final_original_source_denominator_factors':poles,'all_C_basis_and_parent_matrix_coefficients_real_QQ_r':True,'native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_n1_quadratic_circle_seven_source.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'poles',poles,'normalizations',unitfactors,'seconds',time.monotonic()-st,'products',K.multiplications,flush=True);return out

if __name__=='__main__':run()
