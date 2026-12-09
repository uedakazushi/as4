"""Two explicit unimodular n-column operations reduce source degrees.

B2<-B2+(n/t)B1-(n/2)B4; B1<-B1+B3-(t/2)(B4+B5).
Track inverse,actualkernel,leftinverse andallC/L coefficients;clear only
perphase t units. Native100/40000bit/100kterms/1mproducts;120s/600s/2GiB.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/first_I_diagonal_linear_parent_reciprocal_n_t_source.json'));K=Field(*sp.symbols('n t'));n,t=map(K,K.parameters);z,o=K.zero,K.one
 def dec(c):
  p=lambda row:K.context.from_dict({tuple(m):fmpq(v)for m,v in row});return K(GaussianMultivariateFraction(K.native,p(c['real']),p(c['imag']),p(c['den'])))
 B0=[[dec(c)for c in row]for row in s['actual_basis_B']];C0=[[[dec(c)for c in co]for co in row]for row in s['actual_cleared_full_C_linear_coefficients']];L0=[[dec(c)for c in row]for row in s['actual_cleared_L_target_rows']];old=archive('certificates/first_I_diagonal_plus_i_all_closed_projective_parent_rank6_rank5_and_full_six_seven_phase_atlas.json.gz')['inherited_global_regular_linear_position_kernel7']['actual_kernel'];R0=[[K(int(j==a))for j in range(12)]for a in old['free_columns']];U=[[K(int(i==j))for j in range(7)]for i in range(7)];Ui=[row[:]for row in U]
 for target,terms in[(2,[(1,n/t),(4,-n/2)]),(1,[(3,o),(4,-t/2),(5,-t/2)])]:
  for row in U:row[target]+=sum((row[j]*c for j,c in terms),z)
  pivot=Ui[target][:]
  for j,c in terms:Ui[j]=[a-c*b for a,b in zip(Ui[j],pivot)]
 assert all(sum((Ui[i][k]*U[k][j]for k in range(7)),z)==int(i==j)for i,j in itertools.product(range(7),repeat=2));C=[[[sum((co[j]*U[j][h]for j in range(7)if co[j]and U[j][h]),z)for h in range(7)]for co in row]for row in C0];L=[[sum((row[j]*U[j][h]for j in range(7)if row[j]and U[j][h]),z)for h in range(7)]for row in L0];scales=[]
 for h in range(7):
  D=K.context.constant(1)
  for row in[co for rr in C for co in rr]+L:
   d=row[h].den;assert all(m[0]==0 for m,v in d.to_dict().items());D=D*(d//D.gcd(d))
  factors=[(str(f/f.leading_coefficient()),int(e))for f,e in D.factor()[1]];assert{f for f,e in factors}<={'t','t - 2','t + 2'};scales.append(K(GaussianMultivariateFraction(K.native,D,K.native.polynomial_zero,K.native.polynomial_one)))
 V=[[c*scales[j]for j,c in enumerate(row)]for row in U];Vi=[[c/scales[i]for c in row]for i,row in enumerate(Ui)];assert all(sum((Vi[i][k]*V[k][j]for k in range(7)),z)==int(i==j)for i,j in itertools.product(range(7),repeat=2));B=[[sum((row[j]*V[j][h]for j in range(7)if row[j]and V[j][h]),z)for h in range(7)]for row in B0];R=[[sum((Vi[i][j]*R0[j][h]for j in range(7)),z)for h in range(12)]for i in range(7)];assert all(sum((R[i][j]*B[j][h]for j in range(12)),z)==int(i==h)for i,h in itertools.product(range(7),repeat=2));C=[[[c*scales[h]for h,c in enumerate(co)]for co in row]for row in C];L=[[c*scales[h]for h,c in enumerate(row)]for row in L];assert all(not c.imag and c.den==K.native.polynomial_one for row in C for co in row for c in co);assert all(not c.imag and c.den==K.native.polynomial_one for row in L for c in row);g=list(map(dec,s['actual_parent_common_kernel_g_div_i']));assert all(not sum((row[j][h]*g[j]for j in range(12)if row[j][h]and g[j]),z)for row in C for h in range(7));assert all(2*c+d==0 for c,d in zip(L[2],L[0]));M=[3*c+n*d for c,d in zip(L[1],L[0])]
 for matrix in[B,R,V,Vi]:
  for row in matrix:
   for c in row:assert all(m[0]==0 for m,v in c.den.to_dict().items());assert{str(f/f.leading_coefficient())for f,e in c.den.factor()[1]}<={'t','t - 2','t + 2'}
 out={'status':'EXACT_GENERAL_LINEAR_PARENT_UNIT_N_REDUCED_SEVEN_PHASE_SOURCE','parameters':['n','t'],'actual_old_phase_from_new_V':[[encode(c)for c in row]for row in V],'actual_inverse_phase_Vi':[[encode(c)for c in row]for row in Vi],'all49_phase_inverse_coefficients_exact_identity':True,'actual_basis_B':[[encode(c)for c in row]for row in B],'actual_left_inverse_R':[[encode(c)for c in row]for row in R],'all49_full_source_left_inverse_coefficients_exact_identity':True,'all84_full_C_unit_kernel_coefficients_exact_zero':True,'actual_parent_common_kernel_g_div_i':s['actual_parent_common_kernel_g_div_i'],'actual_common_D':s['actual_common_D'],'actual_common_D_factors':s['actual_common_D_factors'],'actual_cleared_full_C_linear_coefficients':[[[encode(c)for c in co]for co in row]for row in C],'actual_cleared_L_target_rows':[[encode(c)for c in row]for row in L],'actual_cleared_preconditioned_L0_M_rows':[[encode(c)for c in row]for row in[L[0],M]],'all7_original_L2_equals_minus_half_L0_coefficients_exact':True,'all_final_phase_poles_are_only_base_t_units':True,'native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_linear_parent_n_reduced_phase_source.json').write_text(json.dumps(out,indent=2)+'\n');degrees=lambda matrix:[[max((m[j]for c in row for m,v in c.real.to_dict().items()),default=-1)for j in range(2)]for row in matrix];print(out['status'],'B_n_col',[max(c.real.degrees()[0]for c in[col[j]for col in B])for j in range(7)],'C_degrees',[max(c.real.degrees()[j]for row in C for co in row for c in co)for j in range(2)],'L0_M_degrees',degrees([L[0],M]),'phase_scales',[str(c.raw)for c in scales],'seconds',time.monotonic()-st,'products',K.multiplications,flush=True);return out

if __name__=='__main__':run()
