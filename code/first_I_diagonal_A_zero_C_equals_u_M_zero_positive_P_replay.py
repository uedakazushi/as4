"""Full coefficient positive P identity modulo the quadratic coefficient field.
The weights have only numerical rational denominators, so both roots remain.
"""
import json,resource,signal,time
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
INPUT='research_inputs/first_I_diagonal_C_equals_u_M_zero_closed_quadratic_positive_P_identity.json.gz'

def run(fresh=None):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('r','z','k'));r,z,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;x=archive(INPUT)
 if fresh is None:fresh=json.load(open(ROOT/'work/A_zero_C_equals_u_M_zero_closed_quadratic_source.json'))
 assert x['source_texts']==fresh['actual_closed_source_texts'];assert x['P_target_text']==fresh['actual_closed_P_target_text'];assert x['target_workingunit_power']==0 and x['coefficient_minpoly']=='k^2-2*k-1'
 q=k*k-2*k-1;unit,factors=q.factor();assert len(factors)==1 and factors[0][1]==1 and factors[0][0].degrees()[2]==2
 source=[a.bound(fmpq_mpoly(t,a.C))for t in x['source_texts']];weights=[a.bound(fmpq_mpoly(t,a.C))for t in x['weights']];target=a.bound(fmpq_mpoly(x['P_target_text'],a.C));assert len(source)==len(weights)==17 and all(v.degrees()[2]<=1 for v in source+weights+[target]);out=a.z;quotients=[]
 for v,w in zip(source,weights):
  p=a.pmul(v,w);qq,rem=divmod(p,q);assert a.bound(a.pmul(qq,q)+rem)==p;out=a.bound(out+rem);quotients.append(qq)
 assert out==target,'FULL_QUADRATIC_COEFFICIENT_POSITIVE_P_IDENTITY'
 out={'status':'ALL_TWO_CONJUGATES_ACTUAL_M_ZERO_POSITIVE_PRINCIPAL_P_IDENTITY_COMPLETE','coefficient_minpoly':str(q),'all_two_conjugates_retained':True,'actual_positive_weights':list(map(str,weights)),'actual_minpoly_product_division_quotients':list(map(str,quotients)),'actual_target':str(target),'target_workingunit_power':0,'all_r_z_k_coefficients_exact':True,'no_parameter_poles':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_M_zero_positive_P_replay.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_M_ZERO_ALL_CLOSED_POSITIVE_P_IDENTITY',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
