"""Actual nil-plus pairing on full plus-i six and jump seven sources.

No Q/Pf assumptions. Native100/40000bit/100k terms/1mproducts;
120s per branch/600s/2GiB. Formal coefficient identities.
"""
import itertools,json,resource,signal,sys,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive

def run(branch='six'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));assert branch in['six','linear','quadratic'];src=archive('certificates/first_I_diagonal_general_parent_indexed_rank_open_unique_rank4_ghost_and_Punit_AS_exclusion.json.gz')['fresh_actual_regular_tensor_source'];atlas=archive('certificates/first_I_diagonal_plus_i_global_projective_parent_rank_jump_etale_three_and_full_six_phase_complement.json.gz');atlas7=archive('certificates/first_I_diagonal_plus_i_all_closed_projective_parent_rank6_rank5_and_full_six_seven_phase_atlas.json.gz');old=archive('certificates/first_I_diagonal_minus_i_global_regular_marker_GL4_and_all_closed_six_phase_source_atlas.json.gz')['fresh_two_global_marker_component_sources']['linear']['regular_marker_source'];K=Field(*sp.symbols('n u A C'if branch=='six'else'h u'if branch=='quadratic'else'n u'));z=K.zero
 if branch=='six':n,u,A,C=map(K,K.parameters);encB=atlas['fresh_regular_actual_six_tensor_source']['actual_C_phase_from_six_tensor_coefficients']
 elif branch=='linear':n,u=map(K,K.parameters);A=1/u;C=(1-n)/u;encB=atlas['fresh_linear_jump_rank5_generic_kernel7']['actual_kernel']['basis']
 else:h,u=map(K,K.parameters);n=1+h+1/h;A=h/u;C=-(h+1)/u;encB=atlas7['fresh_global_regular_quadratic_position_seven_tensor_source']['actual_C_phase_from_seven_tensor_phases']
 def dec(c):
  pp=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,pp(c['real']),pp(c['imag']),pp(c['den'])))
 def par(c):
  def pp(a):
   assert all(not any(m[4:])for m,v in a)
   return sum((K(v)*__import__('functools').reduce(lambda a,b:a*b,(vv**int(e)for vv,e in zip([n,u,A,C],m)),K.one)for m,v in a),z)
  return(pp(c['real'])+K('I')*pp(c['imag']))/pp(c['den'])
 B=[[dec(c)for c in row]for row in encB];dim=len(B[0]);Cb=[[[par(c)for c in row]for row in cb]for cb in src['actual_C_basis']];F=[[par(c)for c in row]for row in old['actual_descended_frame']];HN=[[par(c)for c in row]for row in src['actual_descended_dual_rows_HN']];FH=[[sum((HN[a][i]*HN[b][j]*F[4*i+j][q]for i,j in itertools.product(range(4),repeat=2)if HN[a][i]and HN[b][j]and F[4*i+j][q]),z)for q in range(12)]for a,b in itertools.product(range(4),repeat=2)];CC=[[[sum((Cb[a][i][j]*B[a][h]for a in range(12)if Cb[a][i][j]and B[a][h]),z)for h in range(dim)]for j in range(12)]for i in range(12)];pair=[[[sum((FH[i][a]*CC[a][b][h]*FH[j][b]for a,b in itertools.product(range(12),repeat=2)if FH[i][a]and CC[a][b][h]and FH[j][b]),z)for h in range(dim)]for j in range(4)]for i in range(4)];beta=pair[1][3]
 if branch=='six':assert all(not c for row in pair for co in row for c in co)
 else:
  assert any(beta)
  assert all((co==beta if (i,j)==(1,3)else co==[-c for c in beta]if (i,j)==(3,1)else not any(co))for i,row in enumerate(pair)for j,co in enumerate(row))
 D=K.context.constant(1)
 for c in beta:D=D*(c.den//D.gcd(c.den))
 poles=[(str(f/f.leading_coefficient()),int(e))for f,e in D.factor()[1]];out={'status':'EXACT_ORIGINAL_PLUS_I_NIL_PLUS_PAIRING_ON_FULL_'+branch.upper()+'_SOURCE','branch':branch,'parameters':[str(p)for p in K.parameters],'actual_regular_dual_rows_HN':[[encode(c)for c in row]for row in HN],'actual_full_nil_plus_pairing_linear_coefficients':[[[encode(c)for c in co]for co in row]for row in pair],'actual_beta_plus_source_row':list(map(encode,beta)),'all96_six_pairing_coefficients_exact_zero':branch=='six','all112_seven_pairing_coefficients_equal_one_beta_block':branch!='six','actual_beta_row_denominator_factors':poles,'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/f'work/first_I_diagonal_plus_i_parent_{branch}_nil_pairing_source.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'beta',[str(c.raw)for c in beta],'seconds',time.monotonic()-st,'products',K.multiplications,flush=True);return out

if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'six')
