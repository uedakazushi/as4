from pathlib import Path
import json,gzip,time,sys,math
import sympy as S
from flint import fmpq,nmod_poly,fmpq_poly
st=time.monotonic();paths=sorted(Path('work/5798_minusone_samples').glob('*.json.gz'),key=lambda p:int(p.name.split('.')[0]));ref=json.load(gzip.open('work/5798_minusone_samples/9.json.gz','rt'));positions=[max(range(1128),key=lambda i:int(fmpq(ref['Y'][i][j]).denominator).bit_length())for j in range(6)];data=[]
for path in paths:
 with gzip.open(path,'rt')as f:d=json.load(f)
 data.append({'tau':d['tau'],'probe':[fmpq(d['Y'][i][j])for j,i in enumerate(positions)]})
data=[d for d in data if d['tau']!=12];train=data[:-4];test=data[-4:];ats=[d['tau']for d in train]
def modular_den(p):
 def rat(v):return int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)%p
 xx=nmod_poly([0,1],p);M=nmod_poly([1],p)
 for a in ats:M*=xx-a
 derivative=M.derivative();bases=[(M//(xx-a))*pow(int(derivative(a)),-1,p)for a in ats];DD=nmod_poly([1],p);degrees=[]
 for j in range(6):
  vals=[rat(d['probe'][j])for d in train];pp=sum((b*v for b,v in zip(bases,vals)),nmod_poly([],p));r0,r1=M,pp;t0,t1=nmod_poly([],p),nmod_poly([1],p);bound=(len(train)-1)//2
  while r1!=0 and r1.degree()>bound:
   q,r=divmod(r0,r1);r0,r1=r1,r;t0,t1=t1,t0-q*t1
  if r1==0 or t1.degree()>len(train)-1-bound:return None
  g=r1.gcd(t1);r1//=g;t1//=g;iv=pow(int(t1.leading_coefficient()),-1,p);r1*=iv;t1*=iv
  if not all(t1(d['tau'])!=0 and r1(d['tau'])==rat(d['probe'][j])*t1(d['tau'])for d in test):return None
  DD=(DD//DD.gcd(t1))*t1;degrees.append([r1.degree(),t1.degree()])
 return list(map(int,DD.coeffs())),degrees

def rat_recon(a,m):
 bound=math.isqrt(m//2);r0,r1=m,a%m;s0,s1=0,1
 while abs(r1)>bound:
  if not r1:return None
  q=r0//r1;r0,r1=r1,r0-q*r1;s0,s1=s1,s0-q*s1
 if not s1 or abs(s1)>bound or math.gcd(r1,s1)!=1 or(a*s1-r1)%m:return None
 if s1<0:r1,s1=-r1,-s1
 return fmpq(r1,s1)
acc=[];modulus=1;degree=None;prev=None;stable=0;records=[];candidate=None;p=1000000007
for count in range(55):
 try:res=modular_den(p)
 except(ZeroDivisionError,ValueError):res=None
 if res is None:
  Path('work/5803_minusone_combined_denominator_CRT.json').write_text(json.dumps({'status':'INSUFFICIENT_POINT_COUNT_OR_BAD_PRIME_NOT_PROOF','sample_count':len(data),'prime':p,'records':records,'seconds':time.monotonic()-st},indent=2)+'\n');print('DEN_CRT_NOT_READY',len(data),p,time.monotonic()-st,flush=True);break
 cs,degs=res
 if degree is None:degree=len(cs)-1;acc=[0]*len(cs)
 if len(cs)-1!=degree:print('SKIP_INCONSISTENT_MODULAR_DEGREE',p,len(cs)-1,degree,flush=True);p=int(S.nextprime(p));continue
 iv=pow(modulus%p,-1,p);acc=[a+modulus*((c-a)%p*iv%p)for a,c in zip(acc,cs)];modulus*=p;rr=[rat_recon(a,modulus)for a in acc]
 if all(c is not None for c in rr):
  key=tuple(map(str,rr));stable=stable+1 if key==prev else 0;prev=key;candidate=rr
 else:stable=0;candidate=None
 records.append({'prime':p,'modulus_bits':modulus.bit_length(),'common_D_degree':degree,'probe_n_d_degrees':degs,'stable_reconstructions':stable});print('DEN_CRT_PRIME',count+1,p,'degree',degree,'bits',modulus.bit_length(),'stable',stable,time.monotonic()-st,flush=True)
 if stable>=2:
  D=fmpq_poly(candidate);den=math.lcm(*(int(c.denominator)for c in D.coeffs()));D*=den;g=math.gcd(*(int(c)for c in D.coeffs()));D/=g
  report={'status':'RECONSTRUCTED_QQ_COMMON_DENOMINATOR_PROPOSAL_NOT_YET_SOURCE_IDENTITY','sample_count':len(data),'probe_positions':[[i,j]for j,i in enumerate(positions)],'D_coefficients':list(map(str,D.coeffs())),'D_degree':D.degree(),'records':records,'seconds':time.monotonic()-st};Path('work/5803_minusone_combined_denominator_CRT.json').write_text(json.dumps(report,indent=2)+'\n');print('PROPOSED_QQ_DENOMINATOR',D.degree(),len(records),time.monotonic()-st,flush=True);break
 p=int(S.nextprime(p))
