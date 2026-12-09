from pathlib import Path
import json,runpy,sys,time
from flint import nmod_mat,fmpz_poly
start=time.monotonic();sys.argv=['6112'];m=runpy.run_path('work/6112_verify_global_two_memberships.py');V,B=m['V'],m['B']
factors=[fmpz_poly([1,4,22,4,1]),fmpz_poly([2,-9,8,7,8])];reports=[]
for fi,F in enumerate(factors):
 found=False
 for prime in [1009,1013,1019,1021,1031,1033,1039,1049]:
  roots=[k for k in range(prime)if int(F(k))%prime==0 and k not in [0,1,prime-1]]
  for at in roots[:2]:
   vec=lambda v:[int(p(at))%prime for p in v]
   sr=nmod_mat([vec(v)for v in V],prime).rank();tr=nmod_mat([vec(v)for v in V+B],prime).rank()
   r={'factor':fi,'prime':prime,'k':at,'source_rank':sr,'source_plus_two_targets_rank':tr};reports.append(r);print(r,flush=True)
   if sr==tr==28:found=True;break
  if found:break
Path('work/6113_further_linear_cover_selector.json').write_text(json.dumps({'status':'FINITE_PRIME_FACTOR_ROOT_SELECTORS_ONLY_NOT_CLOSED_PROOF','records':reports,'seconds':time.monotonic()-start},indent=2)+'\n')
