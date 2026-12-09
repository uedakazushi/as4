"""Actual all-n nilpluspairing on the unimodular n-reduced seven source.

Primitive beta divides only an explicitly factored base t unit. Native
100/40000bit/100kterms/1mproducts;120s/600s/2GiB. No realpoint assumption.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/first_I_diagonal_linear_parent_n_reduced_phase_source.json'));old=json.load(open(ROOT/'work/first_I_diagonal_linear_parent_reciprocal_n_t_source.json'));K=Field(*sp.symbols('n t'));n,t=map(K,K.parameters);z,o=K.zero,K.one;ii=K('I')
 def dec(c):
  pp=lambda row:K.context.from_dict({tuple(m):fmpq(v)for m,v in row});return K(GaussianMultivariateFraction(K.native,pp(c['real']),pp(c['imag']),pp(c['den'])))
 F=[[dec(c)for c in row]for row in old['actual_descended_frame']];C=[[[dec(c)for c in co]for co in row]for row in s['actual_cleared_full_C_linear_coefficients']];v=[z,t-2,z,o];e=[o,z,-1/(t+2),2*(n-1)/(t*t-4)];V=[[sum((v[a]*F[4*a+b][j]for a in range(4)if v[a]and F[4*a+b][j]),z)for j in range(12)]for b in range(4)];pair=[[[sum((V[a][i]*C[i][j][h]*V[b][j]for i,j in itertools.product(range(12),repeat=2)if V[a][i]and C[i][j][h]and V[b][j]),z)for h in range(7)]for b in range(4)]for a in range(4)];assert all(pair[a][b][h]==-pair[b][a][h]for a,b,h in itertools.product(range(4),range(4),range(7)));assert all(not sum((pair[a][b][h]*vv[b]for b in range(4)),z)for vv in[v,e]for a,h in itertools.product(range(4),range(7)));beta=[c/(1-ii)for c in pair[1][2]];assert all(not c.imag and c.den==K.native.polynomial_one for c in beta);g=K.context.constant(0)
 for c in beta:g=g.gcd(c.real)
 factors=[(str(f/f.leading_coefficient()),int(ex))for f,ex in g.factor()[1]];assert{f for f,ex in factors}<={'t','t - 2','t + 2'};primitive=[K(GaussianMultivariateFraction(K.native,c.real//g,K.native.polynomial_zero,K.native.polynomial_one))for c in beta];assert primitive[0]and not any(m[0]for m,v in primitive[0].real.to_dict().items());out={'status':'EXACT_ALL_N_UNIT_REDUCED_SOURCE_NIL_PLUS_PAIRING_AND_PRIMITIVE_BETA','actual_full_nil_plus_pairing':[[[encode(c)for c in co]for co in row]for row in pair],'actual_primitive_beta_row':list(map(encode,primitive)),'actual_beta_unit_content_factors':factors,'all112_actual_pairing_coefficients_fresh':True,'both_parent_vectors_in_pairing_kernel_exact':True,'actual_pairing_beta_equals_one_minus_i_times_recorded_unit_times_primitive':True,'native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_linear_parent_n_reduced_nil_pairing.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'beta',[str(c.raw)for c in primitive],'unit',factors,'products',K.multiplications,'seconds',time.monotonic()-st,flush=True);return out

if __name__=='__main__':run()
