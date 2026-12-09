"""Unequalnumericbound reconstruction fromEXISTING16prime profiles only.
No newpoints/primes. Probeonly,wholeelapsed chargedwith547.3s prefix.
"""
import json,math,time
from flint import fmpq
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_global_real_Q_parameter_module_finite_replay import parse

def candidates(a,M):
 out={};bits=M.bit_length()
 for db in range(0,bits-8,8):
  nb=bits-db-4;r0,r1=M,a;t0,t1=0,1
  if not a:return[fmpq(0)]
  while abs(r1)>(1<<nb):q,r=divmod(r0,r1);r0,r1=r1,r;t0,t1=t1,t0-q*t1
  if t1<0:r1,t1=-r1,-t1
  if t1 and t1<=(1<<db)and math.gcd(r1,t1)==1 and(r1-a*t1)%M==0:out[str(fmpq(r1,t1))]=fmpq(r1,t1)
 return list(out.values())
def run():
 st=time.monotonic();report=json.load(open(ROOT/'work/global_real_Q_parameter_module_parallel_final_report.json'));primes=[r['prime']for r in report['profiles']];assert len(primes)==16;columns=[0,50,135,200,269];first=(ROOT/f'work/global_real_Q_primefield_module_{primes[0]}_weights.txt').read_text().splitlines()[1].split(',');keys=[]
 for j in columns:
  mon=sorted(parse(first[j]));keys.extend((j,mon[k])for k in sorted(set([0,len(mon)//2,len(mon)-1])))
 CRT=[0]*len(keys);M=1;prev=None;Mp=None
 for count,p in enumerate(primes,1):
  parts=(ROOT/f'work/global_real_Q_primefield_module_{p}_weights.txt').read_text().splitlines()[1].split(',');co={j:parse(parts[j])for j in columns};iv=pow(M%p,-1,p);CRT=[a+M*((co[j].get(mon,0)-a)%p*iv%p)for a,(j,mon)in zip(CRT,keys)];M*=p
  if count==12:prev=CRT[:];Mp=M
 out=[]
 for key,a,b in zip(keys,prev,CRT):
  ca=candidates(a,Mp);cb=candidates(b,M);old={str(q)for q in ca};stable=[q for q in cb if str(q)in old];print('NUMERIC_BOUNDS_SAMPLE',key,'12candidates',[(abs(int(q.numerator)).bit_length(),int(q.denominator).bit_length())for q in ca],'16candidates',[(abs(int(q.numerator)).bit_length(),int(q.denominator).bit_length())for q in cb],'stable',list(map(str,stable)),flush=True);out.append({'key':[key[0],list(key[1])],'candidate12':list(map(str,ca)),'candidate16':list(map(str,cb)),'stable':list(map(str,stable)),'residue12':str(a),'residue16':str(b)})
 result={'status':'EXISTING16PRIME_UNBALANCED_NUMERIC_SAMPLE_ONLY_NOT_PROOF','samples':out,'modulus12':str(Mp),'modulus16':str(M),'prefix_seconds_charged':547.3,'seconds':time.monotonic()-st};assert 547.3+result['seconds']<600
 (ROOT/'work/global_real_Q_module_numeric_sample_reconstruction.json').write_text(json.dumps(result,indent=2)+'\n');print('NUMERIC_SAMPLE_SECONDS',result['seconds'],flush=True);return result
if __name__=='__main__':run()
