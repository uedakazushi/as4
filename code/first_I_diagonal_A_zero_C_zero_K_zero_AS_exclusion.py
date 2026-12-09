"""C=0,K=0: one actual positive b-linear Q relation forces beta=0."""
import json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();a.units.append(k);x=json.load(open(ROOT/'work/A_zero_C_zero_nonzero_k_AS_linear.json'));row=list(map(a.decode,x['actual_linear_rows'][1]));K=u*u*k-k*k-k-1;assert row[:3]==[a.poly(4*K),a.poly(4*K),a.Z];unit=n*k*u*u*(u*u-1);a.unit(unit);q=a.mul(a.sub(row[3],a.poly(unit)),a.inv(a.poly(K)));a.unit(q[1]);assert a.add(a.poly(unit),a.mul(a.poly(K),q))==row[3];out={'status':'ALL_CLOSED_C_ZERO_K_ZERO_ORIGINAL_AS_EXCLUDED_BY_ACTUAL_POSITIVE_BLINEAR_Q','actual_positive_original15Q_weights':x['actual_positive_original15Q_blinear_weights'][1],'actual_blinear_row':x['actual_linear_rows'][1],'actual_K':a.encode(a.poly(K)),'actual_nonzero_beta_coefficient_unit':a.encode(a.poly(unit)),'actual_b_coefficient_minus_unit_K_quotient':a.encode(q),'all_parameter_congruence_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/A_zero_C_zero_K_zero_AS_exclusion.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_C0_K_ZERO_ACTUAL_AS_EXCLUSION',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
