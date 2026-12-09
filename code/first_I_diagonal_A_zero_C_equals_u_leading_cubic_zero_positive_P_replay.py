"""All c=k^3-k^2+3k-1 roots: parameter necessities imply actual P=0 on M-unit AS.

The determinant target is a working unit times B*Pphase modulo smalllinear;
B=-r*M/2 is a unit by the prior allclosed M=0 exclusion.
"""
import json,resource,signal,time
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
INPUT='research_inputs/first_I_diagonal_C_equals_u_leading_cubic_zero_positive_P_identity.json.gz'

def run(fresh=None):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','k'));n,r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;K=r*k-k*k-k-1;J=r-2*k-1;H=r-3*k-2;L=n*r+r*r-r+1;M=(k*k+1)*(n+3*r)-2*(r-1);a.units=[n,n-1,n+1,n-3,r,r-1,r+1,k,k-1,k+1,K,J,H,L]
 if fresh is None:fresh=json.load(open(ROOT/'work/A_zero_C_equals_u_parameter_norm_and_minors.json'))
 module=json.load(open(ROOT/'work/A_zero_C_equals_u_quadratic_algebra_module_source.json'));base=list(map(a.decode,fresh['actual_base_linear_coefficients']));P=list(map(a.decode,module['actual_P_target']));assert base[1]==a.poly(-r*M/2);scale=a.decode(fresh['actual_P_elimination_unit_scale']);a.unit(scale[0]);a.unit(scale[1]);raw=a.sub(a.mul(base[1],P[0]),a.mul(base[0],P[1]));T=a.bound(fmpq_mpoly(fresh['actual_P_elimination_target_text'],a.C));assert a.mul(raw,scale)==a.poly(T);assert a.sub(a.mul(base[1],P[1]),a.mul(P[1],base[1]))==a.Z
 x=archive(INPUT);assert x['coefficient_minpoly']=='k^3-k^2+3*k-1';q=k**3-k*k+3*k-1;unit,factors=q.factor();assert len(factors)==1 and factors[0][1]==1 and factors[0][0].degrees()[2]==3
 original=[a.bound(fmpq_mpoly(t,a.C))for t in fresh['actual_parameter_necessary_source_texts']];closed=[];source_quot=[]
 for p in original+[T]:
  qq,rem=divmod(p,q);assert a.bound(a.pmul(qq,q)+rem)==p;closed.append(a.bound(rem));source_quot.append(qq)
 target=closed.pop();assert list(map(str,closed))==x['source_texts']and str(target)==x['target_text'];weights=[a.bound(fmpq_mpoly(t,a.C))for t in x['weights']];assert len(closed)==len(weights)==17 and all(p.degrees()[2]<=2 for p in closed+weights);total=a.z;product_quot=[]
 for v,w in zip(closed,weights):
  p=a.pmul(v,w);qq,rem=divmod(p,q);assert a.bound(a.pmul(qq,q)+rem)==p;total=a.bound(total+rem);product_quot.append(qq)
 assert total==target,'ALL_CONJUGATES_POSITIVE_PARAMETER_PRINCIPAL_P_ELIMINATION_IDENTITY'
 out={'status':'ALL_THREE_CONJUGATES_LEADING_CUBIC_ZERO_POSITIVE_ACTUAL_P_ELIMINATION_IDENTITY_COMPLETE','coefficient_minpoly':str(q),'all_three_conjugates_retained':True,'actual_small_linear_B_equals_minus_rM_over_two':True,'actual_P_elimination_bridge_all_coefficients_exact':True,'actual_closed_parameter_source_texts':list(map(str,closed)),'actual_source_and_target_minpoly_division_quotients':list(map(str,source_quot)),'actual_positive_weights':list(map(str,weights)),'actual_product_minpoly_division_quotients':list(map(str,product_quot)),'actual_P_elimination_target':str(target),'all_n_r_k_coefficients_exact':True,'no_parameter_poles':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_leading_cubic_zero_positive_P_replay.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_LEADING_CUBIC_ZERO_ALL_CLOSED_POSITIVE_PARAMETER_P_IDENTITY',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
