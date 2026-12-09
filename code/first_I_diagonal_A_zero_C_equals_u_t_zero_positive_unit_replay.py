"""All k=+-i parameter necessity pullbacks and positive working-unit identity."""
import json,resource,signal,time
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
INPUT='research_inputs/first_I_diagonal_C_equals_u_t_zero_closed_quadratic_positive_unit_identity.json.gz'

def run(fresh=None):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','k'));n,r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;a.units=[r-1];x=archive(INPUT)
 if fresh is None:fresh=json.load(open(ROOT/'work/A_zero_C_equals_u_parameter_norm_and_minors.json'))
 assert x['coefficient_minpoly']=='k^2+1';q=k*k+1;unit,factors=q.factor();assert len(factors)==1 and factors[0][1]==1 and factors[0][0].degrees()[2]==2
 original=[a.bound(fmpq_mpoly(t,a.C))for t in fresh['actual_parameter_necessary_source_texts']];source=[];source_quot=[]
 for p in original:
  qq,rem=divmod(p,q);assert a.bound(a.pmul(qq,q)+rem)==p;source.append(a.bound(rem));source_quot.append(qq)
 assert list(map(str,source))==x['source_texts'];target=a.bound(fmpq_mpoly(x['target_text'],a.C));assert target==(r-1)**3;a.unit(target)
 weights=[a.bound(fmpq_mpoly(t,a.C))for t in x['weights']];assert len(weights)==len(source)==17 and all(p.degrees()[2]<=1 for p in source+weights);total=a.z;product_quot=[]
 for v,w in zip(source,weights):
  p=a.pmul(v,w);qq,rem=divmod(p,q);assert a.bound(a.pmul(qq,q)+rem)==p;total=a.bound(total+rem);product_quot.append(qq)
 assert total==target,'ALL_CONJUGATES_FULL_PARAMETER_WORKING_UNIT_IDENTITY'
 out={'status':'ALL_TWO_CONJUGATES_k_SQUARE_PLUS_ONE_ZERO_POSITIVE_PARAMETER_WORKING_UNIT_IDENTITY_COMPLETE','coefficient_minpoly':str(q),'all_two_conjugates_retained':True,'actual_closed_parameter_source_texts':list(map(str,source)),'actual_source_minpoly_division_quotients':list(map(str,source_quot)),'actual_positive_weights':list(map(str,weights)),'actual_product_minpoly_division_quotients':list(map(str,product_quot)),'actual_workingunit_target':str(target),'all_n_r_k_coefficients_exact':True,'no_parameter_poles':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_t_zero_positive_unit_replay.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_t_ZERO_ALL_CLOSED_POSITIVE_PARAMETER_UNIT_IDENTITY',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
