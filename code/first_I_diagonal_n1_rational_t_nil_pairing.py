"""Fresh original nil-plus pairing on reciprocal seven source.

All4x4x7 coefficients are actual F*C*F products; native bounded source
arithmetic100/40000bit/100kterms/1mproducts;120s/600s/2GiB.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/first_I_diagonal_n1_rational_descended_t_source.json'));K=Field(sp.Symbol('t'));t=K(K.parameters[0]);z=K.zero
 def dec(c):
  pp=lambda row:K.context.from_dict({tuple(m):fmpq(v)for m,v in row});return K(GaussianMultivariateFraction(K.native,pp(c['real']),pp(c['imag']),pp(c['den'])))
 F=[[dec(c)for c in row]for row in s['actual_descended_frame']];C=[[[dec(c)for c in co]for co in row]for row in s['actual_cleared_full_C_linear_coefficients']];v=[z,t-2,z,K.one];V=[[sum((v[a]*F[4*a+b][j]for a in range(4)if v[a]and F[4*a+b][j]),z)for j in range(12)]for b in range(4)];pair=[[[sum((V[a][i]*C[i][j][h]*V[b][j]for i,j in itertools.product(range(12),repeat=2)if V[a][i]and C[i][j][h]and V[b][j]),z)for h in range(7)]for b in range(4)]for a in range(4)]
 assert all(pair[a][b][h]==-pair[b][a][h]for a,b,h in itertools.product(range(4),range(4),range(7)));beta=pair[1][2];assert any(beta)
 # v3=e0=1 and e2=-1/(t+2),so B12 is a unit multiple of the quotient pairing.
 assert all(sum((pair[a][b][h]*v[b]for b in range(4)),z)==0 for a,h in itertools.product(range(4),range(7)))
 e=[K.one,z,-1/(t+2),z];assert all(sum((pair[a][b][h]*e[b]for b in range(4)),z)==0 for a,h in itertools.product(range(4),range(7)))
 candidate=[z,3*t,z,t,-K.one,K.one,z];value=sum((c*v for c,v in zip(beta,candidate)),z);phi=K.context.gens()[0]**2-2;assert value.den.gcd(phi)==K.context.constant(1);remR=value.real%phi;remI=value.imag%phi
 out={'status':'EXACT_ORIGINAL_N1_RATIONAL_T_NIL_PLUS_PAIRING_SOURCE','actual_full_nil_plus_pairing':[[[encode(c)for c in co]for co in row]for row in pair],'actual_beta12_row':list(map(encode,beta)),'all112_pairing_coefficients_freshly_generated':True,'both_parent_vectors_in_pairing_kernel_exact':True,'t2_two_candidate_phases':list(map(encode,candidate)),'actual_beta_on_closed_candidate':encode(value),'candidate_beta_real_remainder_mod_t2_two':str(remR),'candidate_beta_imag_remainder_mod_t2_two':str(remI),'candidate_has_zero_nil_plus_pairing':not(remR or remI),'native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_n1_rational_t_nil_pairing.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'candidatezero',out['candidate_has_zero_nil_plus_pairing'],'beta',[str(c.raw)for c in beta],'seconds',time.monotonic()-st,flush=True);return out

if __name__=='__main__':run()
