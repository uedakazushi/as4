from pathlib import Path
import json,gzip,time
from flint import fmpq,nmod_poly
st=time.monotonic();samples=[json.load(gzip.open(p,'rt'))for p in Path('work/5829_minusone_small_target_samples').glob('*.json.gz')];samples.sort(key=lambda d:d['tau']);train=samples[:-3];held=samples[-3:];prime=1000000007;ats=[s['tau']for s in train];x=nmod_poly([0,1],prime);M=nmod_poly([1],prime)
for a in ats:M*=x-a
Md=M.derivative();basis=[(M//(x-a))*pow(int(Md(a)),-1,prime)for a in ats]
def rat(s):c=fmpq(s);return int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
def rr(vals):
 p=sum((b*v for b,v in zip(basis,vals)),nmod_poly([],prime))
 if not p:return nmod_poly([],prime),nmod_poly([1],prime)
 r0,r1=M,p;t0,t1=nmod_poly([],prime),nmod_poly([1],prime);bound=(len(ats)-1)//2
 while r1 and r1.degree()>bound:
  q,r=divmod(r0,r1);r0,r1=r1,r;t0,t1=t1,t0-q*t1
 assert r1 and t1.degree()<=len(ats)-1-bound;g=r1.gcd(t1);n,d=r1//g,t1//g;iv=pow(int(d.leading_coefficient()),-1,prime);return n*iv,d*iv
D=nmod_poly([1],prime);positions=[];maxn=0
for i in range(192):
 for j in range(4):
  n,d=rr([rat(s['Y'][i][j])for s in train]);assert all(d(s['tau'])and n(s['tau'])==rat(s['Y'][i][j])*d(s['tau'])for s in held),(i,j);new=D//D.gcd(d)*d
  if new.degree()>D.degree():positions.append([i,j]);print('NEW_TARGET_DENOMINATOR_FACTOR',i,j,'Ddegree',new.degree(),'n/d',n.degree(),d.degree(),time.monotonic()-st,flush=True)
  D=new;maxn=max(maxn,n.degree())
out={'status':'MODULAR_ALL768_TARGET_COEFFICIENTS_RATIONAL_PROPOSAL_NOT_PROOF','prime':prime,'sample_count':len(samples),'all768_heldout_checked':True,'probe_positions':positions,'D_degree':D.degree(),'D_coefficients_modprime':list(map(int,D.coeffs())),'maximum_numerator_degree':maxn,'seconds':time.monotonic()-st};Path('work/5837_minusone_all_target_denominator_probe.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'D',D.degree(),'probes',positions,'seconds',out['seconds'],flush=True)
