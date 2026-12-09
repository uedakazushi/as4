"""Actual nil pairing on the full Bpoint source and its T2 specialization.

The dual frame uses(nil+,nil-,d,a),which is regular at Bpoint. No actual
parent is used as a frame vector there. Native100/40000bit/100kterms/
1mproducts;120s/600s/2GiB. FormalGaussian projections assume no realpoint.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=archive('certificates/first_I_diagonal_general_parent_indexed_rank_open_unique_rank4_ghost_and_Punit_AS_exclusion.json.gz')['fresh_actual_regular_tensor_source'];atlas=archive('certificates/first_I_diagonal_plus_i_global_projective_parent_rank_jump_etale_three_and_full_six_phase_complement.json.gz');b=atlas['fresh_projective_Bpoint_allclosed_rank6_kernel6'];old=archive('certificates/first_I_diagonal_minus_i_global_regular_marker_GL4_and_all_closed_six_phase_source_atlas.json.gz')['fresh_two_global_marker_component_sources']['linear']['regular_marker_source'];K=Field(*sp.symbols('n u'));z=K.zero
 def dec(c,atA0=False):
  def pol(a):
   out={}
   for m,v in a:
    if atA0 and any(m[2:]):continue
    assert atA0 or not any(m[2:]);key=tuple(m[:2]);out[key]=out.get(key,fmpq(0))+fmpq(v)
   return K.context.from_dict(out)
  return K(GaussianMultivariateFraction(K.native,pol(c['real']),pol(c['imag']),pol(c['den'])))
 B=[[dec(c)for c in row]for row in b['actual_kernel']['basis']];Cb=[[[dec(c)for c in row]for row in cb]for cb in src['actual_C_basis']];F=[[dec(c)for c in row]for row in old['actual_descended_frame']];HN=[[dec(c,True)for c in row]for row in src['actual_descended_dual_rows_HN']];FH=[[sum((HN[a][i]*HN[d][j]*F[4*i+j][q]for i,j in itertools.product(range(4),repeat=2)if HN[a][i]and HN[d][j]and F[4*i+j][q]),z)for q in range(12)]for a,d in itertools.product(range(4),repeat=2)];CC=[[[sum((Cb[a][i][j]*B[a][h]for a in range(12)if Cb[a][i][j]and B[a][h]),z)for h in range(6)]for j in range(12)]for i in range(12)];pair=[[[sum((FH[i][a]*CC[a][b][h]*FH[j][b]for a,b in itertools.product(range(12),repeat=2)if FH[i][a]and CC[a][b][h]and FH[j][b]),z)for h in range(6)]for j in range(4)]for i in range(4)]
 def remG(pol):
  out={}
  for m,v in pol.to_dict().items():key=(int(m[0]),int(m[1])%4);out[key]=out.get(key,fmpq(0))+(-1)**(int(m[1])//4)*v
  return{k:v for k,v in out.items()if v}
 assert all(not c for row in pair for co in row for c in co);D=K.context.constant(1)
 for row in pair:
  for co in row:
   for c in co:D=D*(c.den//D.gcd(c.den))
 factors=[(str(f/f.leading_coefficient()),int(e))for f,e in D.factor()[1]];out={'status':'EXACT_ORIGINAL_PLUS_I_BPOINT_NIL_PLUS_PAIRING_IDENTICALLY_ZERO_ON_WHOLE_ORIGINAL_LINEAR_SOURCE','parameters':['n','u'],'actual_regular_dual_rows_HN':[[encode(c)for c in row]for row in HN],'actual_nil_plus_pairing_linear_coefficient_matrices':[[[encode(c)for c in co]for co in row]for row in pair],'all96_original_nil_pairing_coefficients_exact_zero':True,'all_pairing_coefficient_denominator_factors':factors,'frame':'actualoriginal dual rows(nil+,nil-,d,a);detu-1/u;columns of its inverse are actual generator images.','closed_T2_logic':'Atu4+1=0,all96actualnilpluspairingcoefficients vanish,with all denominators structuralunits. Thus every original source tensor at the Bpoint has B_nilplus=0. The existing entire original normal-nil targetAS exclusion applies;no Q/Punitnecessary point is declared absent here.','native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_plus_i_Bpoint_full_nil_pairing_zero.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,'poles',factors,flush=True);return out


if __name__=='__main__':run()
