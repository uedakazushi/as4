from pathlib import Path
import gzip,json,time,math
from fractions import Fraction
from flint import nmod_mpoly_ctx
st=time.monotonic();out=[]
def rr(a,m):
 a%=m;bound=math.isqrt(m//2);r0,r1=m,a;t0,t1=0,1
 while abs(r1)>bound:
  q=r0//r1
  r0,r1=r1,r0-q*r1
  t0,t1=t1,t0-q*t1
 if not t1 or abs(t1)>bound or math.gcd(r1,t1)!=1:raise ValueError('no bounded rational reconstruction')
 if t1<0:r1,t1=-r1,-t1
 assert (r1-a*t1)%m==0
 return Fraction(r1,t1)
for j in[0,1,2,5,8,11,14]:
 p=Path('work/5994_canonical_left_kernel_pilot/ff_save/states')/(str(j)+'_0.gz');ls=gzip.open(p,'rt').read().splitlines();prime=int(ls[ls.index('combined_prime')+1]);assert prime==9223372036854775783;ctx=nmod_mpoly_ctx.get(('k','tau'),prime);d={}
 for line in ls[ls.index('combined_di')+1:ls.index('combined_primes_ni')]:
  a,b,c=map(int,line.split());d[a,b]=c
 for line in ls[ls.index('g_di')+1:ls.index('combined_ni')]:
  a,b,num,den=map(int,line.split());assert (a,b)not in d;d[a,b]=num*pow(den,-1,prime)%prime
 poly=ctx.from_dict(d);scalar,factors=poly.factor();lifts=[]
 for factor,e in factors:
  terms=factor.to_dict();lift={}
  for ex,c in terms.items():
   try:lift[str(ex)]=str(rr(int(c),prime))
   except ValueError:lift[str(ex)]=None
  lifts.append({'factor_mod_p':str(factor),'multiplicity':e,'rational_reconstruction_proposal':lift})
 rec={'index':j,'prime':prime,'factor_count':len(factors),'factors':lifts};out.append(rec);print('FACTORED',j,[(len(f.to_dict()),e)for f,e in factors],flush=True)
Path('work/6000_modular_annihilator_denominator_factors.json').write_text(json.dumps({'status':'FINITE_PRIME_FACTORIZATION_AND_COEFFICIENT_LIFT_PROPOSALS_ONLY_NOT_CHAR0_PROOF','records':out,'seconds':time.monotonic()-st},indent=2)+'\n')
