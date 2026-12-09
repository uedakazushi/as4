from pathlib import Path
import gzip,json,time
from flint import fmpq,fmpq_poly
st=time.monotonic();samples=[]
for p in Path('work/5618_tau_samples').glob('*.json.gz'):
 with gzip.open(p,'rt')as f:j=json.load(f)
 samples.append(j)
samples.sort(key=lambda j:j['tau']);train=samples[:-2];test=samples[-2:];ats=[fmpq(j['tau'])for j in train];M=fmpq_poly([1]);xx=fmpq_poly([0,1])
for a in ats:M*=xx-a
Md=M.derivative();bases=[(M//(xx-a))/Md(a)for a in ats]
def reconstruct(vals):
 pp=sum((fmpq(v)*b for v,b in zip(vals,bases)),fmpq_poly([]))
 if not pp:return fmpq_poly([]),fmpq_poly([1])
 bound=(len(ats)-1)//2;r0,r1=M,pp;t0,t1=fmpq_poly([]),fmpq_poly([1])
 while r1 and r1.degree()>bound:
  q,r=divmod(r0,r1);r0,r1=r1,r;t0,t1=t1,t0-q*t1
 if not r1 or t1.degree()>len(ats)-1-bound:return None
 g=r1.gcd(t1);r1//=g;t1//=g;co=t1.leading_coefficient();r1/=co;t1/=co
 if any(not t1(a)or r1(a)!=fmpq(v)*t1(a)for a,v in zip(ats,vals)):return None
 return r1,t1
out=[];allheld=True
for i in range(6):
 row=[]
 for j in range(12):
  rr=reconstruct([s['L'][i][j]for s in train]);assert rr is not None
  n,d=rr;held=all(d(s['tau'])and n(s['tau'])==fmpq(s['L'][i][j])*d(s['tau'])for s in test);allheld=allheld and held;row.append({'n':list(map(str,n.coeffs())),'d':list(map(str,d.coeffs())),'held_out_pass':held})
 out.append(row)
# A representative of the large selected-minor witness denominators.
ref=samples[0];pos=max(((i,j)for i,row in enumerate(ref['Y'])for j,c in enumerate(row)),key=lambda ij:int(fmpq(ref['Y'][ij[0]][ij[1]]).denominator).bit_length());rr=reconstruct([s['Y'][pos[0]][pos[1]]for s in train]);probe=None
if rr:
 n,d=rr;probe={'position':pos,'numerator_degree':n.degree(),'denominator_degree':d.degree(),'held_out_pass':all(d(s['tau'])and n(s['tau'])==fmpq(s['Y'][pos[0]][pos[1]])*d(s['tau'])for s in test)}
report={'status':'RATIONAL_FUNCTION_PROPOSAL_ONLY_NOT_GENERIC_IDENTITY','sample_count':len(samples),'training_count':len(train),'heldout_count':len(test),'all_linear_forms_held_out_pass':bool(allheld),'linear_forms':out,'witness_probe':probe,'seconds':time.monotonic()-st};Path('work/5620_triple_tau_rational_reconstruction.json').write_text(json.dumps(report,indent=2)+'\n');print('LINEAR_RR',len(samples),bool(allheld),'maxnd',max(max(len(c['n'])-1,len(c['d'])-1)for row in out for c in row),'WITNESS_RR',probe,time.monotonic()-st,flush=True)
