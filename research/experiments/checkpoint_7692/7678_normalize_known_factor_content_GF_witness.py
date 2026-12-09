from pathlib import Path
import struct,gzip,runpy,json,sys,time
from flint import nmod_poly
read=runpy.run_path('work/7673_check_fixed_GF_source_witnesses.py')['decode_witness']
def normalize(path,outpath):
 W=read(path);p=W['prime'];sf=[nmod_poly([a*pow(b,-1,p)%p,1],p)for a,b in W['known_linear_factors']];raw=bytearray(struct.pack('<IIQqIII',0x41533455,4,p,W['kappa'],W['rows'],W['sources'],W['targets']))
 for s in [W['matrix_raw_sha256'],W['trace_raw_sha256']]:b=s.encode();raw+=struct.pack('<I',len(b))+b
 for key in W['keys']:raw+=struct.pack('<I',key)
 for a,b in W['known_linear_factors']:raw+=struct.pack('<QQ',a,b)
 before=0;after=0;maxdegree=-1;support=[]
 for t in W['target_weights']:
  raw+=struct.pack('<I',t['key']);count=0
  for N,e0 in t['weights']:
   before+=len(N);F=nmod_poly(N,p);e=e0.copy()
   if F:
    count+=1
    for f in range(6):
     while F:
      q,r=divmod(F,sf[f])
      if r:break
      F=q;e[f]+=1
   else:e=[0]*6
   coefficients=[int(c)for c in F.coeffs()];after+=len(coefficients);maxdegree=max(maxdegree,len(coefficients)-1);raw+=struct.pack('<6qI',*e,len(coefficients))
   for c in coefficients:raw+=struct.pack('<Q',c)
  support.append(count)
 Path(outpath).write_bytes(gzip.compress(raw,mtime=0));return dict(status='GF_WITNESS_KNOWN_FACTOR_CONTENT_NORMALIZED_PENDING_INDEPENDENT_CHECK',prime=p,before_coefficients=before,after_coefficients=after,maxdegree=maxdegree,supports=support,output=outpath)
if __name__=='__main__':
 report=normalize(sys.argv[1],sys.argv[2]);Path(sys.argv[3]).write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
