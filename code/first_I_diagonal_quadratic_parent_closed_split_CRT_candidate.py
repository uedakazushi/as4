"""Bounded split-prime rational reconstruction over the entire quadratic field.

Discovery only: two embeddings retain both coefficients. Up to32 split
59-bit primes,512 points per embedding,2m cells,120s stages/600s/2GiB.
Native full original phase/r/two-field-coefficient replay is mandatory.
"""
import argparse,gc,hashlib,json,math,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly
from first_I_diagonal_quadratic_parent_rs_closed_field_matrix import build
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
# Reuse precisely the bounded finite-field evaluation/interpolation algorithm;
# omit only its large raw grid archive in this separate discovery method.
from first_I_diagonal_quadratic_parent_rs_closed_field_modular_interpolation import one_prime as original_one_prime
import inspect
src=inspect.getsource(original_one_prime)
a=src.index("gridpath=ROOT/");b=src.index('AA.clear();',a)
src=src[:a]+src[b:];exec(src,globals())
from flint import nmod_mat,nmod_poly
CASE='split'

def rr(a,M):
 if not a:return fmpq(0)
 bound=math.isqrt(M//2);r0,r1=M,a;t0,t1=0,1
 while abs(r1)>bound:
  q,r=divmod(r0,r1);r0,r1=r1,r;t0,t1=t1,t0-q*t1
 if t1<0:r1,t1=-r1,-t1
 if not t1 or t1>bound or math.gcd(r1,t1)!=1:return None
 return fmpq(r1,t1)

def run(case='t2_25over6',prefix_seconds=270):
 global CASE
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));d=build(case);N=d['N']//2;c1=d['minimal_coeff_c1'];disc=c1*c1-4;sel=d['field_metadata'];polys0=d['polys'];pairs=[];look={};mid=[];tid=[]
 def pairid(a,b):
  key=(a,b)
  if key not in look:look[key]=len(pairs);pairs.append(key)
  return look[key]
 for i in range(N):
  mid.append([pairid(d['matrixids'][2*i][2*j],d['matrixids'][2*i+1][2*j])for j in range(N)])
  tid.append([pairid(d['targetids'][2*i][h],d['targetids'][2*i+1][h])for h in range(2)])
 fielddata={'matrixids':mid,'targetids':tid,'variables':[[j,0,0]for j in range(N)],'N':N,'pinned_inputs':d['pinned_inputs']};print('SPLIT_INPUT',case,N,'coefficientpairs',len(pairs),flush=True)
 CRT=None;M=1;prime=2**59;Qdeg=ndeg=None;last=None;prime_records=[]
 for count in range(1,33):
  signal.alarm(120)
  while True:
   prime=int(sp.nextprime(prime+1))
   if pow(disc%prime,(prime-1)//2,prime)==1:break
  sq=int(sp.sqrt_mod(disc,prime));roots=[(-c1+sq)*pow(2,-1,prime)%prime,(-c1-sq)*pow(2,-1,prime)%prime];profs=[]
  for emb,root in enumerate(roots):
   CASE=f'{case}_splitprime{prime}_embedding{emb}';fielddata['polys']=[polys0[a]+root*polys0[b]for a,b in pairs];profs.append(one_prime(fielddata,prime,512,st-prefix_seconds))
  a,b=profs;assert a['common_denominator_degree']==b['common_denominator_degree']and a['numerator_degree']==b['numerator_degree'];qdeg=a['common_denominator_degree'];numdeg=a['numerator_degree']
  if Qdeg is None:Qdeg=qdeg;ndeg=numdeg
  assert(Qdeg,ndeg)==(qdeg,numdeg)
  aa=a['actual_common_q_coefficients_mod_p']+[v for row in a['actual_numerator_coefficient_rows_mod_p']for v in row];bb=b['actual_common_q_coefficients_mod_p']+[v for row in b['actual_numerator_coefficient_rows_mod_p']for v in row];assert len(aa)==len(bb);iv=pow((roots[1]-roots[0])%prime,-1,prime);vals=[]
  for v,w in zip(aa,bb):
   B=(w-v)*iv%prime;A=(v-roots[0]*B)%prime;vals.extend([A,B])
  if CRT is None:CRT=vals;M=prime
  else:
   inv=pow(M%prime,-1,prime);CRT=[x+M*((y-x)%prime*inv%prime)for x,y in zip(CRT,vals)];M*=prime
  prime_records.append({'prime':prime,'roots':roots,'qdegree':qdeg,'numerator_degree':numdeg});assert time.monotonic()-st+prefix_seconds<600
  print('SPLIT_CRT',case,count,'modulusbits',M.bit_length(),'q',Qdeg,'num',ndeg,'seconds',time.monotonic()-st,flush=True)
  if count%4:continue
  signal.alarm(120);test=[rr(CRT[j],M)for j in sorted(set([0,1,2,3,len(CRT)//3,len(CRT)//2,len(CRT)-4,len(CRT)-3,len(CRT)-2,len(CRT)-1]))];fingerprint=[str(v)if v is not None else None for v in test];stable=last==fingerprint and all(v is not None for v in test);last=fingerprint
  if not stable:continue
  coeff=[rr(v,M)for v in CRT]
  if any(v is None for v in coeff):print('SPLIT_RR_NOT_READY',count,flush=True);continue
  maximum_bits=max(max(abs(int(v.numerator)).bit_length(),int(v.denominator).bit_length())for v in coeff);assert maximum_bits<=40000
  q=[[str(coeff[2*k+c])for k in range(Qdeg+1)]for c in range(2)];assert q[0][-1]=='1'and q[1][-1]=='0';off=2*(Qdeg+1);weights=[[],[]]
  for j,var in enumerate(sel['source_field_variables']):
   for h in range(2):
    co=[]
    for k in range(ndeg+1):
     for c in range(2):
      value=coeff[off+2*(k*2*N+2*j+h)+c]
      if value:co.append([k,c,str(value)])
    if co:weights[h].append([j,co])
  candidate={'status':'SPLIT_CRT_RATIONAL_WEIGHTS_CANDIDATE_ONLY_REQUIRES_NATIVE_FULL_REPLAY','case':case,'minimal_polynomial':[1,c1,1],'Q_in_r_field_coefficients':q,'weights':weights,'field_metadata':sel,'pinned_inputs':d['pinned_inputs'],'prime_records':prime_records,'maximum_candidate_coefficient_bits':maximum_bits,'prefix_seconds':prefix_seconds,'seconds':time.monotonic()-st}
  path=ROOT/f'work/quadratic_parent_closed_{case}_split_CRT_{count}primes_candidate.json.gz';write_new_archive(path,candidate);print('SPLIT_CRT_CANDIDATE_READY',path,'bits',maximum_bits,'seconds',time.monotonic()-st,flush=True);signal.alarm(0);return candidate
 raise AssertionError('Preset32primebound_no_exact_claim')

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--case',default='t2_25over6');ap.add_argument('--prefix-seconds',type=float,default=270);a=ap.parse_args();run(a.case,a.prefix_seconds)
