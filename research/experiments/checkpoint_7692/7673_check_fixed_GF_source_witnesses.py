from pathlib import Path
import gzip,struct,hashlib,json,sys,time,runpy
from flint import nmod_poly
codec=runpy.run_path('work/7664_fixed_GF_matrix_codec.py')['decode_fixed_GF_matrix']
def decode_witness(path):
 raw=gzip.open(path,'rb').read();at=0
 def rd(n):
  nonlocal at
  v=raw[at:at+n];assert len(v)==n;at+=n;return v
 def u32():return struct.unpack('<I',rd(4))[0]
 def u64():return struct.unpack('<Q',rd(8))[0]
 def string():return rd(u32()).decode()
 assert(u32(),u32())==(0x41533455,4);p=u64();k=struct.unpack('<q',rd(8))[0];m,ns,nt=u32(),u32(),u32();matrixsha=string();tracesha=string();keys=[u32()for _ in range(ns+nt)];sf=[[u64(),u64()]for _ in range(6)];targets=[]
 for t in range(nt):
  key=u32();weights=[]
  for j in range(ns):
   e=list(struct.unpack('<6q',rd(48)));n=u32();F=[u64()for _ in range(n)];assert all(0<=c<p for c in F);assert not F or F[-1];weights.append((F,e))
  targets.append({'key':key,'weights':weights})
 assert at==len(raw)
 return dict(prime=p,kappa=k,rows=m,sources=ns,targets=nt,matrix_raw_sha256=matrixsha,trace_raw_sha256=tracesha,keys=keys,known_linear_factors=sf,target_weights=targets,raw_sha256=hashlib.sha256(raw).hexdigest())
def verify(matrix,witness):
 start=time.monotonic();M=codec(matrix);W=decode_witness(witness);p=M['prime'];ns=M['sources'];assert W['matrix_raw_sha256']==M['raw_sha256'];assert (W['prime'],W['kappa'],W['rows'],W['sources'],W['targets'])==(p,M['kappa'],M['rows'],ns,M['targets']);assert W['known_linear_factors']==M['known_linear_factors'];assert W['keys']==[c['key']for c in M['columns']]
 factors=[nmod_poly([a*pow(b,-1,p)%p,1],p)for a,b in M['known_linear_factors']];cache={}
 def power(f,e):
  assert e>=0
  if (f,e)not in cache:cache[f,e]=factors[f]**e
  return cache[f,e]
 checked=0;negative=0;details=[]
 for t,entry in enumerate(W['target_weights']):
  T=M['columns'][ns+t];assert entry['key']==T['key'];clearing=[max([0]+[-e[f]for N,e in entry['weights']if N])for f in range(6)];den=nmod_poly([1],p)
  for f,e in enumerate(clearing):den*=power(f,e)
  weights=[]
  for N,e in entry['weights']:
   F=nmod_poly(N,p)
   if N:
    for f in range(6):F*=power(f,e[f]+clearing[f])
   weights.append(F)
  for row in range(M['rows']):
   rhs=nmod_poly([],p)
   for j,F in enumerate(weights):
    if F:rhs+=F*nmod_poly(M['columns'][j]['polynomial_coefficients'][row],p)
   lhs=den*nmod_poly(T['polynomial_coefficients'][row],p);assert lhs==rhs,(t,row)
   if row==0:assert lhs+den!=rhs;negative+=1
   checked+=1
  details.append({'target':T['key'],'source_support':sum(bool(F)for F in weights),'common_known_factor_denominator_exponents':clearing})
 return dict(status='PASS_INDEPENDENT_FULL_GF_SOURCE_WITNESS_POLYNOMIAL_IDENTITIES',prime=p,kappa=M['kappa'],matrix_raw_sha256=M['raw_sha256'],witness_raw_sha256=W['raw_sha256'],identities=checked,target_plus1_rejections=negative,details=details,seconds=time.monotonic()-start,scope='Exact finite-field polynomial identities after clearing only six known-SF factors. No characteristic-zero membership or AS exclusion.')
if __name__=='__main__':
 r=verify(sys.argv[1],sys.argv[2]);Path(sys.argv[3]).write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['identities'],r['seconds'],flush=True)
