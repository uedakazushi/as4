from pathlib import Path
import json,math,time
from fractions import Fraction
st=time.monotonic();files=[Path('work/5010_third_point_modular_rational_functions.json')]+sorted(Path('work').glob('5011_third_point_rational_functions_p*.json'));records=[json.loads(p.read_text())for p in files];shape=records[0]['rational_functions'];primes=[r['prime']for r in records];M=math.prod(primes)
def rational(a):
 if not a:return '0'
 bound=math.isqrt(M//2);r0,r1=M,a;t0,t1=0,1
 while abs(r1)>bound:
  q=r0//r1;r0,r1=r1,r0-q*r1;t0,t1=t1,t0-q*t1
 if t1<0:r1,t1=-r1,-t1
 if not(0<t1<=bound and math.gcd(r1,t1)==1 and (r1-a*t1)%M==0):return None
 return str(Fraction(r1,t1))
failed=[];out=[]
for j in range(5):
 row=[]
 for k in range(16):
  assert all(r['rational_functions'][j][k]is not None for r in records)
  ans={}
  for key in ['numer','denom']:
   length=len(shape[j][k][key]);assert all(len(r['rational_functions'][j][k][key])==length for r in records),(j,k,key)
   cs=[]
   for ix in range(length):
    val=0;mod=1
    for r in records:
     p=r['prime'];a=r['rational_functions'][j][k][key][ix];val+=mod*((a-val)*pow(mod,-1,p)%p);mod*=p
    assert mod==M;c=rational(val)
    if c is None:failed.append([j,k,key,ix])
    cs.append(c)
   ans[key]=cs
  row.append(ans)
 out.append(row)
report={'status':'QQ_CANDIDATE_ONLY_REQUIRES_EXACT_SOURCE_VERIFICATION','primes':primes,'CRT_modulus':str(M),'basis':records[0]['basis'],'functions':records[0]['functions'],'rational_functions':out,'failed_rational_reconstructions':failed,'seconds':time.monotonic()-st};Path('work/5012_third_point_QQ_candidates.json').write_text(json.dumps(report,indent=2)+'\n');print('QQ_CANDIDATES','primes',primes,'failed',len(failed),'of',sum(len(v[key])for row in out for v in row for key in ['numer','denom']),time.monotonic()-st,flush=True)
