from pathlib import Path
import json,gzip,time
from flint import nmod_poly
st=time.monotonic();d=json.loads(gzip.decompress(Path('work/3330_formIII_even_parametric_samples.json.gz').read_bytes()));prime=d['prime'];X=nmod_poly([0,1],prime);samples=d['samples'];report=[]
def fit(data,bound):
 F=nmod_poly([],prime);G=nmod_poly([1],prime)
 for x,y in data:
  F+=G*((y-int(F(x)))*pow(int(G(x)),-1,prime)%prime);G*=X-x
 r0,r1=G,F;t0,t1=nmod_poly([],prime),nmod_poly([1],prime)
 while r1 and r1.degree()>bound:
  q,r=divmod(r0,r1);r0,r1=r1,r;t0,t1=t1,t0-q*t1
 if not r1:return nmod_poly([],prime),nmod_poly([1],prime)
 h=r1.gcd(t1);p=r1//h;q=t1//h;lc=int(q[q.degree()]);return p*pow(lc,-1,prime),q*pow(lc,-1,prime)
for idx in [0,1,10,100,500,1000,1385]:
 if idx>=len(d['sources']):continue
 for target in [0,3]:
  for N in [8,16,24,32,48,64,96,128,192,256]:
   if len(samples)<N+2:continue
   points=[(r['lambda'],r['W'][idx][target])for r in samples];p,q=fit(points[:N],N//2);ok=all(int(p(x))==y*int(q(x))%prime for x,y in points);rec={'weight_index':idx,'target':target,'sample_count':len(samples),'training':N,'numerator_degree':p.degree(),'denominator_degree':q.degree(),'all_samples_match':ok}
   if ok:rec['denominator_factors']=[(str(f),int(e))for f,e in q.factor()[1]];rec['p_coefficients']=[int(c)for c in p];rec['q_coefficients']=[int(c)for c in q];report.append(rec);print('RATIONAL_CURVE_FIT',rec,flush=True);break
  else:report.append({'weight_index':idx,'target':target,'sample_count':len(samples),'status':'NO_VERIFIED_SMALL_DEGREE_FIT'});print('NO_SMALL_FIT',idx,target,len(samples),flush=True)
Path('work/3332_formIII_extended_rational_fit_GF.json').write_text(json.dumps({'status':'FINITE_FIELD_RATIONAL_INTERPOLATION_DISCOVERY_NOT_QQ_PROOF','reports':report,'seconds':time.monotonic()-st},indent=2)+'\n')
