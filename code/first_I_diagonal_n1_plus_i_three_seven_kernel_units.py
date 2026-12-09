"""Fresh n1 rational and h=+i,-i seven kernels with actual unit minors.

No specialization of an intermediate bad phase frame. Native source
100/40000bit inherited; scalar1600/250000bit/100kterms/1mproducts;
120s/600s/2GiB.
"""
import json,resource,signal,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=archive('certificates/first_I_diagonal_plus_i_global_projective_parent_rank_jump_etale_three_and_full_six_phase_complement.json.gz');b=archive('certificates/first_I_diagonal_plus_i_all_closed_projective_parent_rank6_rank5_and_full_six_seven_phase_atlas.json.gz');K=ScalarField(sp.Symbol('u'));z,o=K.zero,K.one;ii=K('I');results=[]
 def dec(c,parameter):
  def pol(row):return sum((K(v)*parameter**int(m[0])*K(K.parameters[0])**int(m[1])for m,v in row),z)
  return(pol(c['real'])+ii*pol(c['imag']))/pol(c['den'])
 def det(A):
  A=[row[:]for row in A];value=o
  for j in range(len(A)):
   i=next(i for i in range(j,len(A))if A[i][j])
   if i!=j:A[i],A[j]=A[j],A[i];value=-value
   c=A[j][j];value*=c;A[j]=[v/c for v in A[j]]
   for i in range(j+1,len(A)):
    c=A[i][j]
    if c:A[i]=[v-c*w for v,w in zip(A[i],A[j])]
  return value
 for label,parameter in[('rational',o),('h_plus_i',ii),('h_minus_i',-ii)]:
  linear=label=='rational';old=a['fresh_linear_jump_rank5_generic_kernel7'if linear else'fresh_quadratic_jump_rank5_generic_kernel7'];M=[[dec(c,parameter)for c in row]for row in old['actual_parent_matrix']]
  if linear:
   B=[[dec(c,o)for c in row]for row in old['actual_kernel']['basis']];R=[[K(int(j==free))for j in range(12)]for free in old['actual_kernel']['free_columns']];rows=old['actual_kernel']['actual_rank_minor_rows'];cols=old['actual_kernel']['actual_rank_minor_columns'];minor=det([[M[i][j]for j in cols]for i in rows]);assert minor==dec(old['actual_indexed5minor'],o);kind='actual5minor'
  else:
   new=b['fresh_global_regular_quadratic_position_seven_tensor_source'];B=[[dec(c,parameter)for c in row]for row in new['actual_C_phase_from_seven_tensor_phases']];R=[[dec(c,parameter)for c in row]for row in new['actual_seven_projection_rows']];rows=new['actual_selected_parent_rows'];minor=det([M[i]for i in rows]+R);assert minor==dec(new['actual_augmented12det'],parameter);kind='actual_augmented12det'
  assert all(not sum((M[i][j]*B[j][h]for j in range(12)),z)for i in range(12)for h in range(7));assert all(sum((R[i][j]*B[j][h]for j in range(12)),z)==int(i==h)for i in range(7)for h in range(7));norm=minor*minor.conjugate();assert norm and not norm.imag;factor=lambda pp:[(str(f/f.leading_coefficient()),int(e))for f,e in pp.factor()[1]];nf,df=factor(norm.real),factor(norm.den);assert{f for f,e in nf+df}<={'u','u - 1','u + 1','u^2 + 1'};D=K.context.constant(1)
  for row in M+B+R:
   for c in row:D=D*(c.den//D.gcd(c.den))
  poles=factor(D);assert{f for f,e in poles}<={'u','u - 1','u + 1','u^2 + 1'};results.append({'position':label,'actual_marker':encode(parameter),'all84_actual_parent_kernel_entries_exact_zero':True,'all49_projection_entries_exact_identity':True,'actual_full_kernel_B':[[encode(c)for c in row]for row in B],'actual_projection_R':[[encode(c)for c in row]for row in R],'rank_lower_witness_kind':kind,'actual_rank_lower_witness':encode(minor),'actual_witness_norm_numerator_factors':nf,'actual_witness_norm_denominator_factors':df,'actual_all_source_denominator_factors':poles});print('N1_FULL_SEVEN_UNIT_WITNESS',label,'seconds',time.monotonic()-st,flush=True)
 out={'status':'EXACT_ALL_CLOSED_N1_PLUS_I_FULL_SEVEN_KERNELS_ON_ALL_THREE_PARENT_POSITIONS','parameters':['u'],'positions':['(1/u,0)','(i/u,-(i+1)/u)','(-i/u,-(1-i)/u)'],'fresh_three_unit_source_witnesses':results,'scalar_products':K.multiplications,'scalar_max_degree':K.max_degrees,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_n1_plus_i_three_seven_kernel_units.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'products',K.multiplications,flush=True);return out

if __name__=='__main__':run()
