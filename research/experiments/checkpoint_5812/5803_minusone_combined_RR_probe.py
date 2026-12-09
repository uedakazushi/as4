from pathlib import Path
import json,gzip,time,sys,math
from flint import fmpq,nmod_poly
st=time.monotonic();samples=[]
for path in Path('work/5798_minusone_samples').glob('*.json.gz'):
 with gzip.open(path,'rt')as f:rec=json.load(f)
 samples.append(rec)
samples=[d for d in samples if d['tau']!=12];samples.sort(key=lambda s:s['tau']);p=int(sys.argv[1])if len(sys.argv)>1 else 1000000007;train=samples[:-3];test=samples[-3:];ats=[s['tau']for s in train];xx=nmod_poly([0,1],p);M=nmod_poly([1],p)
for a in ats:M*=xx-a
Md=M.derivative();basis=[(M//(xx-a))*pow(int(Md(a)),-1,p)for a in ats]
def rat(s):v=fmpq(s);return int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)%p
def rr(vals):
 pp=sum((basis[i]*int(v)for i,v in enumerate(vals)),nmod_poly([],p))
 if pp==0:return nmod_poly([],p),nmod_poly([1],p)
 bound=(len(train)-1)//2;r0,r1=M,pp;t0,t1=nmod_poly([],p),nmod_poly([1],p)
 while r1!=0 and r1.degree()>bound:
  q,r=divmod(r0,r1);r0,r1=r1,r;t0,t1=t1,t0-q*t1
 if r1==0 or t1.degree()>len(train)-1-bound:return None
 g=r1.gcd(t1);r1//=g;t1//=g;iv=pow(int(t1.leading_coefficient()),-1,p);r1*=iv;t1*=iv
 if any(t1(a)==0 or r1(a)!=int(v)*t1(a)for a,v in zip(ats,vals)):return None
 return r1,t1
ref=next(s for s in samples if s['tau']==9);positions=[max(range(1128),key=lambda i:int(fmpq(ref['Y'][i][j]).denominator).bit_length())for j in range(6)];reports=[];DD=nmod_poly([1],p);allheld=True
for j,i in enumerate(positions):
 try:r=rr([rat(s['Y'][i][j])for s in train])
 except(ZeroDivisionError,ValueError):r=None
 if r is None:reports.append({'position':[i,j],'rational_reconstruction':False});allheld=False;continue
 n,d=r;held=all(d(s['tau'])!=0 and n(s['tau'])==rat(s['Y'][i][j])*d(s['tau'])for s in test);allheld=allheld and held
 reports.append({'position':[i,j],'n_degree':n.degree(),'d_degree':d.degree(),'held_out':bool(held),'denominator':list(map(int,d.coeffs()))});DD=(DD//DD.gcd(d))*d
out={'status':'MODULAR_RATIONAL_FUNCTION_PROPOSAL_ONLY_NOT_PROOF','prime':p,'samples':len(samples),'train':len(train),'heldout':len(test),'all_six_probes_pass_heldouts':bool(allheld),'probes':reports,'common_denominator_coefficients':list(map(int,DD.coeffs()))if allheld else None,'common_denominator_degree':DD.degree()if allheld else None,'seconds':time.monotonic()-st};Path('work/5803_minusone_combined_RR_probe_'+str(p)+'.json').write_text(json.dumps(out,indent=2)+'\n');print('MODULAR_RR_PROBE',p,len(samples),bool(allheld),[(r.get('n_degree'),r.get('d_degree'),r.get('held_out'))for r in reports],time.monotonic()-st,flush=True)
