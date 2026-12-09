from pathlib import Path
import json,time
from flint import nmod_mat
st=time.monotonic();records=[]
for stem in ['3376_PML_canonical_prime1','3433_PML_largeprime_M5']:
 lines=Path('work/'+stem+'.out.all').read_text().splitlines();p,n,m=map(int,lines[0].split());entries=[]
 for l in lines[1:]:i,j,co=l.split(' ',2);entries.append((int(i),int(j),list(map(int,co.strip().strip('[]').split()))))
 tests=[0,1,p-1,(p+1)//2,2,3,4,7,19]
 for at in tests:
  M=nmod_mat(n,m,p)
  for i,j,co in entries:
   val=0
   for c in reversed(co):val=(val*at+c)%p
   if val:M[i,j]=val
  rank=M.rank();record={'prime':p,'parameter':at,'kernel_evaluation_rank':rank,'row_count':n};records.append(record);print(record,time.monotonic()-st,flush=True)
Path('work/3443_GF_kernel_saturation_probe.json').write_text(json.dumps({'status':'GF_EVALUATION_PROBE_NO_GLOBAL_SATURATION_PROOF','records':records,'any_rank_drop':any(r['kernel_evaluation_rank']<r['row_count']for r in records),'seconds':time.monotonic()-st},indent=2)+'\n')
