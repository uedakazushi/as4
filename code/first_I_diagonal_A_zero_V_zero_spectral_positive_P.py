"""Native QQ and cubic-field positive actual-P identities for two closed V poles."""
import json,time,signal,resource,hashlib
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish
INPUT='research_inputs/first_I_diagonal_A_zero_V_zero_k_third_and_D3_closed_positive_P_weights.json.gz'

def run(tag,fresh,fixed):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();x=fresh;names=('N','c')if tag=='third'else('N','c','k');a=Arithmetic();a.C=fmpq_mpoly_ctx.get(names);a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*len(names);q=None if tag=='third'else a.C.gen(2)**3+a.C.gen(2)**2+a.C.gen(2)+3;weights=fixed['cases'][tag]['weights'];assert len(weights)==len(x['source_texts']);out=a.z;records=[]
 for idx,(text,wt)in enumerate(zip(x['source_texts'],weights)):
  p=a.bound(fmpq_mpoly(text,a.C));w=a.bound(fmpq_mpoly(wt,a.C))
  if q is not None:assert w.degrees()[2]<3
  prod=a.pmul(p,w)
  if q is None:rem=prod;qh=None
  else:
   quotient,rem=divmod(prod,q);assert prod==a.bound(a.pmul(quotient,q)+rem);qh=hashlib.sha256(str(quotient).encode()).hexdigest()
  out=a.bound(out+rem);records.append({'weight_sha256':hashlib.sha256(wt.encode()).hexdigest(),'q_division_hash':qh})
 power=fixed['cases'][tag]['power'];assert power==0;T=a.bound(fmpq_mpoly(x['actual_P_unit_target_text'],a.C));assert out==T;result={'tag':tag,'all_char_zero_positive_P_coefficients_exact':True,'all_product_minpoly_division_multiplybacks_exact':True,'target_D_power':power,'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('PASS_V0_SPECTRAL_CLOSED_AS_EXCLUSION',tag,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 return finish(result,a,st)
