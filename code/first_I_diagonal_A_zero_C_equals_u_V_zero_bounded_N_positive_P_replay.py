"""Bounded char-zero QQ[k] coefficient identity; no parameter poles.

The 707 by 1101 discovery system is not a proof input.  Replay the 23
fixed polynomial weights in all seven coefficients of N directly.
"""
import json,resource,signal,time
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
INPUT='research_inputs/first_I_diagonal_C_equals_u_V_zero_bounded_N_coefficient_positive_P_identity.json.gz'

def run(fresh=None):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('k',));a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0];x=archive(INPUT)
 if fresh is None:fresh=json.load(open(ROOT/'work/A_zero_C_equals_u_V_zero_N_full_core_source.json'))
 assert x['source_vector_texts']==fresh['actual_Macaulay_source_vector_texts']and x['P_target_vector_text']==fresh['actual_Macaulay_P_target_vector_text']and x['owners']==fresh['actual_Macaulay_owners'];assert x['coefficient_ring']=='QQ[k]'and x['N_degree_bound']==6 and x['k_product_degree_bound']==100
 def vector(text):
  vv=[a.bound(fmpq_mpoly(t,a.C))for t in text[1:-1].split(',')];assert len(vv)==7;return vv
 source=[vector(t)for t in x['source_vector_texts']];target=vector(x['P_target_vector_text']);weights=[a.bound(fmpq_mpoly(t,a.C))for t in x['weights']];assert len(source)==len(weights)==23;total=[a.z for _ in range(7)]
 for row,w in zip(source,weights):
  for j,p in enumerate(row):total[j]=a.bound(total[j]+a.pmul(p,w))
 assert total==target,'ALL_7_N_COEFFICIENTS_OF_GLOBAL_V_ZERO_POSITIVE_P_IDENTITY'
 out={'status':'ALL_CLOSED_V_ZERO_BOUNDED_N_COEFFICIENT_POSITIVE_PRINCIPAL_P_IDENTITY_COMPLETE','actual_positive_weights':list(map(str,weights)),'actual_target_vector_text':x['P_target_vector_text'],'all_seven_N_and_all_k_coefficients_exact':True,'no_coefficient_field_parameter_poles':True,'coefficient_ring':'QQ[k]','native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_V_zero_bounded_N_positive_P_replay.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_V_ZERO_ALL_CLOSED_BOUNDED_N_POSITIVE_P_IDENTITY',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
