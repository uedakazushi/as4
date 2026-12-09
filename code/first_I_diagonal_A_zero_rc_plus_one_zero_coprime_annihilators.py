"""Two coprime polynomial annihilators exclude the entire closed E=rc+1 parent."""
import json,time,signal,resource,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish
INPUT='research_inputs/first_I_diagonal_A_zero_rc_plus_one_zero_two_coprime_annihilator_weights.json.gz'

def run(fresh,fixed):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','k'));a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;x=fresh;source=[a.bound(fmpq_mpoly(t,a.C))for t in x['source_texts']];T=a.bound(fmpq_mpoly(x['actual_P_unit_target_text'],a.C));records=[];gs=[]
 for case in fixed["cases"]:
  degree=case["degree"]
  g=a.bound(fmpq_mpoly(case['annihilator_text'],a.C));ws=case['weights'];assert len(ws)==len(source);total=a.z
  for p,t in zip(source,ws):w=a.bound(fmpq_mpoly(t,a.C));total=a.bound(total+a.pmul(p,w))
  assert total==a.pmul(g,T);gs.append(g);records.append({'degree':degree,'annihilator_text':str(g),'weight_hashes':[hashlib.sha256(t.encode()).hexdigest()for t in ws],'all_char_zero_coefficients_exact':True});print('E0_NATIVE_ANN_PASS',degree,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
 gcd=a.bound(gs[0].gcd(gs[1]));assert gcd==a.o;out={'actual_two_identities':records,'actual_gcd_text':str(gcd),'all_closed_coefficient_values_covered_by_coprime_annihilators':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('PASS_ALL_CLOSED_RC_PLUS_ONE_ZERO_AS_EXCLUSION',a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 return finish(out,a,st)
