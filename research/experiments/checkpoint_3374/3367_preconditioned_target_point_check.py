from pathlib import Path
import time,json
from flint import nmod_mat
st=time.monotonic();point=3
with open('work/3364_PML_preconditioned_M5.coo')as f:
 p,m,n,e=map(int,f.readline().split());M=nmod_mat(n,m,p)
 for line in f:
  values=list(map(int,line.split()));i,j,l=values[:3];v=0
  for c in reversed(values[3:]):v=(v*point+c)%p
  M[j,i]=v
print('PRECONDITIONED_POINT_MATRIX_READY',n,m,time.monotonic()-st,flush=True);R,rank=M.rref();pivs=[];j=0
for i in range(rank):
 while not R[i,j]:j+=1
 pivs.append(j);j+=1
nsrc=1665;sr=sum(c<nsrc for c in pivs);flags=[not any(R[i,nsrc+k]for i in range(sr,rank))for k in range(m-nsrc)];meta=json.loads(Path('work/3364_PML_preconditioned_M5.json').read_text());rec={'status':'GF_POINT_ALL14_PROJECTED_SQUARE_SOURCE_MEMBERSHIP_NOT_GLOBAL_PROOF','point':point,'prime':p,'source_rank':sr,'augmented_rank':rank,'forms':meta['projected_forms_origin'],'individual_target_membership_flags':flags,'seconds':time.monotonic()-st};Path('work/3367_preconditioned_target_point_check.json').write_text(json.dumps(rec,indent=2,default=int)+'\n');print('PRECONDITIONED_TARGET_POINT_CHECK',rec,flush=True)
