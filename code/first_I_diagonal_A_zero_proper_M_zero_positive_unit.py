"""All-closed qminus positive unit identity, exact char0 coefficients."""
import json,resource,signal,time,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish
INPUT='research_inputs/first_I_diagonal_A_zero_proper_M_zero_qminus_positive_unit_weights.json.gz'

def run(fresh,fixed):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('r','c','S','k'));r,c,S,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;q=k*k-2*k-1;x=fresh;source=[];sh=[]
 rawD=a.bound(fmpq_mpoly(x['unit_D_raw_text'],a.C));Dq=a.bound(fmpq_mpoly(x['unit_D_q_quotient_text'],a.C));assert rawD==a.bound(a.pmul(Dq,q)+fmpq_mpoly(x['unit_D_text'],a.C))
 assert q.factor()[1]==[(q,1)]
 for rec,want in zip(x['records'],x['source_texts']):
  p=a.bound(fmpq_mpoly(rec['raw_polynomial_text'],a.C));quot,rem=divmod(p,q);assert p==a.bound(a.pmul(quot,q)+rem);assert str(rem)==want;source.append(a.bound(rem));sh.append(hashlib.sha256(str(quot).encode()).hexdigest())
 weights=fixed['weights'];assert len(weights)==len(source);out=a.z;qh=[]
 for i,(p,wt)in enumerate(zip(source,weights)):
  w=a.bound(fmpq_mpoly(wt,a.C));assert w.degrees()[-1]<2
  prod=a.pmul(p,w);quot,rem=divmod(prod,q);assert prod==a.bound(a.pmul(quot,q)+rem);out=a.bound(out+rem);qh.append(hashlib.sha256(str(quot).encode()).hexdigest())
 power=fixed['power'];D=a.bound(fmpq_mpoly(x['unit_D_text'],a.C));T=a.o
 for j in range(power):
  prod=a.pmul(T,D);quot,rem=divmod(prod,q);assert prod==a.bound(a.pmul(quot,q)+rem);T=a.bound(rem)
 assert out==T;out={'all_source_product_and_target_q_division_multiplybacks_exact':True,'all_char_zero_coefficients_exact':True,'both_coefficient_conjugates_preserved':True,'unit_target_power':power,'source_division_hashes':sh,'product_division_hashes':qh,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('PASS_ALL_CLOSED_PROPER_M0_AS_EXCLUSION',a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 return finish(out,a,st)
