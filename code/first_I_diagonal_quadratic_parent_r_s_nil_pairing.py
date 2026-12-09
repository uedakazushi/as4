"""Actual nil pairing, with a global unit dual frame (v,b,e,a)."""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=json.load(open(ROOT/'work/first_I_diagonal_quadratic_parent_r_s_source.json'));ss=json.load(open(ROOT/'work/first_I_diagonal_quadratic_parent_r_s_C_L_polynomial_source.json'));K=Field(*sp.symbols('r s'));r,s=map(K,K.parameters);z,o=K.zero,K.one;ii=K('I')
 def dec(c):
  p=lambda row:K.context.from_dict({tuple(m):fmpq(v)for m,v in row});return K(GaussianMultivariateFraction(K.native,p(c['real']),p(c['imag']),p(c['den'])))
 def elem(p):return K(GaussianMultivariateFraction(K.native,p,K.native.polynomial_zero,K.native.polynomial_one))
 F=[[dec(c)for c in row]for row in src['actual_descended_frame']];C=[[[dec(c)for c in co]for co in row]for row in ss['actual_polynomial_C']];v=list(map(dec,src['actual_real_nil_v']));e=list(map(dec,src['actual_real_parent_e']));a=list(map(dec,src['actual_real_AC_complement_a']));b=[z,o,z,z];H=[v,b,e,a]
 assert e[0]*a[2]-e[2]*a[0]==1 and v[3]==b[1]==1
 V=[[sum((v[a]*F[4*a+b][j]for a in range(4)if v[a]and F[4*a+b][j]),z)for j in range(12)]for b in range(4)]
 pair=[[[sum((V[a][i]*C[i][j][h]*V[b][j]for i,j in itertools.product(range(12),repeat=2)if V[a][i]and C[i][j][h]and V[b][j]),z)for h in range(7)]for b in range(4)]for a in range(4)]
 assert all(pair[a][b][h]==-pair[b][a][h]for a,b,h in itertools.product(range(4),range(4),range(7)))
 assert all(not sum((pair[a][b][h]*vv[b]for b in range(4)),z)for vv in[v,e]for a,h in itertools.product(range(4),range(7)))
 beta=[sum((b[i]*pair[i][j][h]*a[j]for i,j in itertools.product(range(4),repeat=2)if b[i]and a[j]),z)/(1-ii)for h in range(7)];assert all(not c.imag for c in beta)
 D=K.context.constant(1)
 for c in beta:D=D*(c.den//D.gcd(c.den))
 gg=K.context.constant(0)
 for c in beta:gg=gg.gcd(c.real*(D//c.den))
 factors=lambda p:[(str(f/f.leading_coefficient()),int(ex))for f,ex in p.factor()[1]];units={'r','s','s - 1','s + 1','r^2*s - 1','r^2*s + 1','r^2*s + 3'};removed=K.context.constant(1)
 for f,ex in gg.factor()[1]:
  if str(f/f.leading_coefficient())in units:removed*=f**int(ex)
 unit=elem(removed)/elem(D);assert{f for p in [unit.real,unit.den]for f,ex in factors(p)}<=units;primitive=[c/unit for c in beta];assert all(not c.imag and c.den==K.native.polynomial_one for c in primitive)
 out={'status':'EXACT_GLOBAL_RS_NIL_PLUS_PAIRING_IN_UNIT_FRAME_AND_PRIMITIVE_BETA','actual_full_nil_plus_pairing':[[[encode(c)for c in co]for co in row]for row in pair],'actual_unit_frame_v_b_e_a':[[encode(c)for c in row]for row in H],'actual_unit_frame_determinant':1,'all112_pairing_coefficients_generated_from_actual_F_C':True,'all112_skew_coefficients_exact':True,'both_v_e_in_pairing_kernel_exact':True,'actual_primitive_beta_row':list(map(encode,primitive)),'actual_Bv_b_a_over_one_minus_i_equals_unit_times_beta':encode(unit),'actual_beta_unit_factorization':[factors(unit.real),factors(unit.den)],'beta_nonzero_in_original_AS_by_global_nil_pairing_rank_two_theorem':True,'native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};(ROOT/'work/first_I_diagonal_quadratic_parent_r_s_nil_pairing.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'beta',[str(c.raw)for c in primitive],'unit',out['actual_beta_unit_factorization'],'products',K.multiplications,'degrees',K.max_degrees,'seconds',time.monotonic()-st,flush=True);signal.alarm(0);return out

if __name__=='__main__':run()
