"""Bounded univariate QQ(s) CRT discovery for actual r1/rs1 beta identities.
Up to32 59bit primes/512 points,120sstages/600s/2GiB/2mcells.
No proof untilfulloriginalphase integerpolynomial replay.
"""
import argparse,gc,inspect,math,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat,nmod_poly
from first_I_diagonal_recognition_polar_curve_conic_matrix import build
from first_I_diagonal_quadratic_parent_rs_modular_rational_interpolation import one_prime as base_one_prime
from first_I_reflected_regular_points import ROOT
from fixed_certificate_archive import write_new_archive
src=inspect.getsource(base_one_prime);a=src.index('gridpath=ROOT/');b=src.index('AA.clear();',a);src=src[:a]+src[b:];exec(src,globals())
def rr(a,M):
 if not a:return fmpq(0)
 bound=math.isqrt(M//2);r0,r1=M,a;t0,t1=0,1
 while abs(r1)>bound:q,r=divmod(r0,r1);r0,r1=r1,r;t0,t1=t1,t0-q*t1
 if t1<0:r1,t1=-r1,-t1
 if not t1 or t1>bound or math.gcd(r1,t1)!=1:return None
 return fmpq(r1,t1)
def run(point='r1',variant='forward'):
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));data=build(point,variant);N=data['N'];CRT=None;modulus=1;prime=2**59;shape=None;last=None;records=[]
 for count in range(1,33):
  prime=int(sp.nextprime(prime+1));profile=one_prime(data,prime,512,st);dims=(profile['common_denominator_degree'],profile['numerator_degree']);shape=shape or dims;assert shape==dims;vals=profile['actual_common_q_coefficients_mod_p']+[c for row in profile['actual_numerator_coefficient_rows_mod_p']for c in row]
  if CRT is None:CRT=vals;modulus=prime
  else:
   iv=pow(modulus%prime,-1,prime);CRT=[a+modulus*((b-a)%prime*iv%prime)for a,b in zip(CRT,vals)];modulus*=prime
  records.append({'prime':prime,'Qdegree':dims[0],'numerator_degree':dims[1]});print('POLAR_CURVE_CRT',point,variant,count,'bits',modulus.bit_length(),'shape',dims,'seconds',time.monotonic()-st,flush=True)
  assert time.monotonic()-st<600
  if count%4:continue
  fingerprint=[str(rr(CRT[j],modulus))for j in sorted(set([0,1,2,len(CRT)//3,len(CRT)//2,len(CRT)-2,len(CRT)-1]))];stable=fingerprint==last and'None'not in fingerprint;last=fingerprint
  if not stable:continue
  coeff=[rr(v,modulus)for v in CRT]
  if any(c is None for c in coeff):continue
  qdeg,ndeg=shape;Q=coeff[:qdeg+1];assert Q[-1]==1;weights=[[],[]];offset=qdeg+1
  for j in range(N):
   for h in range(2):
    co=[[k,str(coeff[offset+k*2*N+2*j+h])]for k in range(ndeg+1)if coeff[offset+k*2*N+2*j+h]]
    if co:weights[h].append([j,co])
  bits=max(max(abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length())for c in coeff);assert bits<=40000;out={'status':'QQ_UNIVARIATE_POLAR_CURVE_WEIGHTS_CANDIDATE_NATIVE_REPLAY_REQUIRED','point':point,'variant':variant,'Q_in_s':list(map(str,Q)),'weights':weights,'matrix_metadata':data['field_metadata'],'pinned_inputs':data['pinned_inputs'],'prime_records':records,'maximum_candidate_bits':bits,'seconds':time.monotonic()-st};path=ROOT/f'work/recognition_polar_curve_{point}_{variant}_{count}primes_candidate.json.gz';write_new_archive(path,out);signal.alarm(0);print('POLAR_CURVE_CANDIDATE_READY',path,'bits',bits,'seconds',time.monotonic()-st,flush=True);return out
 raise AssertionError('Preset32primes exhausted')
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--point',default='r1');ap.add_argument('--variant',default='forward');a=ap.parse_args();run(a.point,a.variant)
