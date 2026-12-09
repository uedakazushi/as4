"""Constrained simultaneous reconstruction fromEXISTING16prime data.
Use stableleadingcoeff denominators;no more CAS/evaluations or capreset.
"""
import json,math,re,time
from pathlib import Path
from flint import fmpq,fmpz_mat
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_global_real_Q_parallel_prime_module_candidate import rr
from first_I_diagonal_global_real_Q_parameter_module_finite_replay import parse

def run():
 st=time.monotonic();old=json.load(open(ROOT/'work/global_real_Q_module_numeric_sample_reconstruction.json'));primes=[r['prime']for r in json.load(open(ROOT/'work/global_real_Q_parameter_module_parallel_final_report.json'))['profiles']];CRT=[0]*270;M=1;previous=None;Mp=None;keys=None
 for count,p in enumerate(primes,1):
  parts=(ROOT/f'work/global_real_Q_primefield_module_{p}_weights.txt').read_text().splitlines()[1].split(',');first=[parse(re.match(r'[+-]?[^+-]+',q)[0])for q in parts];mons=[next(iter(q))for q in first]
  if keys is None:keys=mons
  vals=[next(iter(q.values()))if mon==key else parse(parts[j]).get(key,0)for j,(q,mon,key)in enumerate(zip(first,mons,keys))];iv=pow(M%p,-1,p);CRT=[a+M*((b-a)%p*iv%p)for a,b in zip(CRT,vals)];M*=p
  if count==12:previous=CRT[:];Mp=M
 stable=[];D=1
 for j,(a,b)in enumerate(zip(previous,CRT)):
  q0=rr(a,Mp);q1=rr(b,M)
  if q0 is not None and q0==q1:D=math.lcm(D,int(q1.denominator));stable.append([j,list(keys[j]),str(q1)])
 print('STABLE_LEADING_NUMERIC_COEFFICIENTS',len(stable),'common_den_bits',D.bit_length(),'den',D,flush=True);a=[int(row['residue16'])for row in old['samples']];N=len(a);rows=[[D]+[(D*x)%M for x in a]]+[[0]+[M if i==j else 0 for j in range(N)]for i in range(N)];B=fmpz_mat(rows).lll();out=[]
 for i in range(N+1):
  d=int(B[i,0]);v=[int(B[i,j])for j in range(1,N+1)]
  if not d:continue
  if d<0:d=-d;v=[-c for c in v]
  if d%D or any((c-d*x)%M for c,x in zip(v,a)):continue
  bits=max(d.bit_length(),*(abs(c).bit_length()for c in v));print('CONSTRAINED_DEN_LLL',i,'denbits',d.bit_length(),'maxbits',bits,'den',d,flush=True);out.append({'denominator':str(d),'maximum_bits':bits})
 result={'status':'STABLE_LEADING_DEN_AND_CONSTRAINED_LLL_CANDIDATES_ONLY','stable_leading_coefficients':stable,'stable_common_denominator':str(D),'constrained_denominator_candidates':out,'modulus':str(M),'seconds':time.monotonic()-st};assert 548+result['seconds']<600
 (ROOT/'work/global_real_Q_module_leading_denominator_probe.json').write_text(json.dumps(result,indent=2)+'\n');print('LEADING_DEN_PROBE_SECONDS',result['seconds'],flush=True);return result
if __name__=='__main__':run()
