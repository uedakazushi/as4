"""Actual B_v(z,a) on A=0, reduced by positive unit parent rows."""
import itertools,json,resource,signal,time
from flint import fmpq
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();z,o=a.Z,a.O;x=json.load(open(ROOT/'work/parent_A_zero_unit_source.json'));Cb=[[[a.decode(c)for c in row]for row in cb]for cb in x['actual_original_C_basis']];H=[[a.decode(c)for c in row]for row in x['actual_descended_dual_rows_HN_A_zero']];R=[[a.decode(c)for c in row]for row in x['actual_reduced_parent_matrix']];W=[[a.decode(c)for c in row]for row in x['actual_positive_original_parent_row_weights']];piv=x['actual_pivot_columns'];prior=archive('certificates/first_I_diagonal_minus_i_global_regular_marker_GL4_and_all_closed_six_phase_source_atlas.json.gz')['fresh_two_global_marker_component_sources']['linear']['regular_marker_source'];zero=(z,z)
 def dec2(c):
  def pp(key):return a.C.from_dict({(m[0],m[1],0,0):fmpq(q)for m,q in c[key]})
  d=pp('den');return(a.norm(pp('real'),d),a.norm(pp('imag'),d))
 F=[[dec2(c)for c in row]for row in prior['actual_descended_frame']]
 def plus(A,B):return(a.add(A[0],B[0]),a.add(A[1],B[1]))
 def scale(A,c):return(a.mul(A[0],c),a.mul(A[1],c))
 def mul(A,B):return(a.sub(a.mul(A[0],B[0]),a.mul(A[1],B[1])),a.add(a.mul(A[0],B[1]),a.mul(A[1],B[0])))
 def total(values):
  ans=zero
  for v in values:ans=plus(ans,v)
  return ans
 def contracted(b):return[total(scale(F[4*i+j][k],a.mul(H[0][i],H[b][j]))for i,j in itertools.product(range(4),repeat=2))for k in range(12)]
 X,Y=contracted(1),contracted(3);beta=[total(scale(mul(X[p],Y[q]),cb[p][q])for p,q in itertools.product(range(12),repeat=2)if cb[p][q][0]and X[p]!=zero and Y[q]!=zero)for cb in Cb];rems=[];positives=[]
 for part in (0,1):
  target=[c[part]for c in beta];weights=[a.total(a.mul(target[piv[k]],W[k][i])for k in range(len(piv)))for i in range(12)];rem=[a.sub(target[j],a.total(a.mul(target[piv[k]],R[k][j])for k in range(len(piv))))for j in range(12)];rems.append(rem);positives.append(weights);print('PARENT_A0_ACTUAL_BETA_COMPONENT',part,'nonzero_original',[i for i,v in enumerate(target)if v[0]],'remaining',[(i,str(v[0].factor())[:600],str(v[1].factor())[:200])for i,v in enumerate(rem)if v[0]],'products',a.products,'seconds',time.monotonic()-st,flush=True)
 complete=not any(v[0]for row in rems for v in row);out={'status':'ACTUAL_NIL_PAIRING_POSITIVE_IN_A0_PARENT_ROWS'if complete else'ACTUAL_NIL_PAIRING_REMAINDER_NEEDS_MORE_PARENT_ROWS_OR_Q','actual_Bv_z_a_old12_phase_coefficients':[[a.encode(c)for c in pair]for pair in beta],'actual_pairing_two_component_positive_parent_weights':[[a.encode(c)for c in row]for row in positives],'actual_pairing_two_component_remainders':[[a.encode(c)for c in row]for row in rems],'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/parent_A_zero_actual_nil_pairing.json').write_text(json.dumps(out,indent=2)+'\n');print('PARENT_A0_ACTUAL_NIL_PAIRING_RESULT',out['status'],a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
