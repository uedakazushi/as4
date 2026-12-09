"""Fixed native all-closed t and qminus positive identities."""
import json,time,signal,resource,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish
INPUT='research_inputs/first_I_diagonal_A_zero_proper_t_and_qminus_closed_positive_weights.json.gz'

def t_zero(fresh,fixed):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','c','k'));n,r,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;q=k*k+1;a.units=[n,n-1,n+1,n-3,r,r-1,r+1,c,c-1];x=fresh;source=[];sh=[]
 for rec,want in zip(x['records'],x['source_texts']):
  p=a.bound(fmpq_mpoly(rec['raw_polynomial_text'],a.C));quot,rem=divmod(p,q);assert p==a.bound(a.pmul(quot,q)+rem);U=a.bound(fmpq_mpoly(rec['unit_content'],a.C));a.unit(U);v=a.bound(fmpq_mpoly(want,a.C));assert rem==a.pmul(U,v);source.append(v);sh.append(hashlib.sha256(str(quot).encode()).hexdigest())
 weights=fixed['cases']['t']['weights'];assert len(weights)==len(source);out=a.z;qh=[]
 for i,(p,wt)in enumerate(zip(source,weights)):
  w=a.bound(fmpq_mpoly(wt,a.C));assert w.degrees()[-1]<2;prod=a.pmul(p,w);quot,rem=divmod(prod,q);assert prod==a.bound(a.pmul(quot,q)+rem);out=a.bound(out+rem);qh.append(hashlib.sha256(str(quot).encode()).hexdigest())
 power=fixed['cases']['t']['power'];D=a.bound(fmpq_mpoly(x['unit_D_text'],a.C));a.unit(D);T=a.o
 for j in range(power):
  prod=a.pmul(T,D);quot,rem=divmod(prod,q);assert prod==a.bound(a.pmul(quot,q)+rem);T=a.bound(rem)
 assert out==T;out={'all_source_content_product_and_target_q_division_multiplybacks_exact':True,'all_char_zero_coefficients_exact':True,'both_coefficient_conjugates_preserved':True,'unit_target_power':power,'source_division_hashes':sh,'product_division_hashes':qh,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('PASS_ALL_CLOSED_PROPER_T_ZERO_AS_EXCLUSION',a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 return finish(out,a,st)

def qminus(fresh,P_fresh,fixed):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();tag='qminus';a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','c','k'));n,r,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;x=fresh;q=fmpq_mpoly(x['minpoly'],a.C);K=r*k-k*k-k-1;M=(k*k+1)*(n+3*r*c)-2*c*(r-1);a.units=[n,n-1,n+1,n-3,r,r-1,r+1,c,c-1,K%q,M%q];source=[];sh=[]
 for rec,want in zip(x['records'],x['source_texts']):
  p=a.bound(fmpq_mpoly(rec['raw_polynomial_text'],a.C));quot,rem=divmod(p,q);assert p==a.bound(a.pmul(quot,q)+rem);U=a.bound(fmpq_mpoly(rec['workingunit_content_text'],a.C));a.unit(U);v=a.bound(fmpq_mpoly(want,a.C));assert rem==a.pmul(U,v);source.append(v);sh.append(hashlib.sha256(str(quot).encode()).hexdigest())
 T=a.bound(fmpq_mpoly(x['actual_P_unit_target_text'],a.C));U=a.bound(fmpq_mpoly(x['target_unit_content_text'],a.C));a.unit(U);rawT=a.bound(fmpq_mpoly(P_fresh['actual_parameter_P_unit_target_text'],a.C));Tq,Trem=divmod(rawT,q);assert rawT==a.bound(a.pmul(Tq,q)+Trem);assert Trem==a.pmul(U,T)
 rawD=n*(n-1)*(n+1)*(n-3)*r*(r-1)*(r+1)*c*(c-1)*(K%q)*(M%q);a.unit(rawD);Dq,D=divmod(rawD,q);assert rawD==a.bound(a.pmul(Dq,q)+D);assert D==fmpq_mpoly(x['unit_D_text'],a.C)
 weights=fixed['cases']['qminus']['weights'];assert len(weights)==len(source);out=a.z;qh=[]
 for i,(p,wt)in enumerate(zip(source,weights)):
  w=a.bound(fmpq_mpoly(wt,a.C));assert w.degrees()[-1]<x['degree'];prod=a.pmul(p,w);quot,rem=divmod(prod,q);assert prod==a.bound(a.pmul(quot,q)+rem);out=a.bound(out+rem);qh.append(hashlib.sha256(str(quot).encode()).hexdigest());print('PROPER_CLOSED_P_NATIVE_PRODUCT',tag,i,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
 power=fixed['cases']['qminus']['power']
 for j in range(power):
  prod=a.pmul(T,D);quot,rem=divmod(prod,q);assert prod==a.bound(a.pmul(quot,q)+rem);T=a.bound(rem)
 assert out==T;out={'tag':tag,'all_source_content_product_and_target_q_division_multiplybacks_exact':True,'all_char_zero_coefficients_exact':True,'both_coefficient_conjugates_preserved':True,'unit_D_target_power':power,'source_division_hashes':sh,'product_division_hashes':qh,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('PASS_ALL_CLOSED_PROPER_CLOSED_P_AS_EXCLUSION',tag,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 return finish(out,a,st)
