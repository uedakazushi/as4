from pathlib import Path
import json,struct,sys,time
from flint import nmod_mat
st=time.monotonic();path=Path(sys.argv[1]);point=int(sys.argv[2]);prime=65537;data=path.read_bytes();magic,rev,ns,nt=struct.unpack_from('<IIII',data,0);pos=16;groups=[];rowkeys=set()
for j in range(ns+nt):
 key,nrows=struct.unpack_from('<II',data,pos);pos+=8;col={}
 for _ in range(nrows):
  row,nterms=struct.unpack_from('<QI',data,pos);pos+=12;value=0
  for __ in range(nterms):
   e,n=struct.unpack_from('<II',data,pos);pos+=8;c=int(data[pos:pos+n]);pos+=n;value=(value+c*pow(point,e,prime))%prime
  if value:col[row]=value;rowkeys.add(row)
 groups.append(col)
assert pos==len(data);mons=sorted(rowkeys);lookup={r:i for i,r in enumerate(mons)}
def dense(col):
 a=[0]*len(mons)
 for k,v in col.items():a[lookup[k]]=v
 return a
M=nmod_mat([dense(c)for c in groups[:ns]],prime);E,rank=M.rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];del M
T=[dense(c)for c in groups[ns:]];co=nmod_mat([[row[j]for j in piv]+[0]*(E.nrows()-rank)for row in T],prime);rem=nmod_mat(T,prime)-co*E;members=[j for j in range(nt)if not any(rem[j,k]for k in range(rem.ncols()))]
rec={'status':'GF_ONLY','binary':str(path),'point':point,'prime':prime,'rows':len(mons),'sources':ns,'rank':rank,'target_members':members,'seconds':time.monotonic()-st};Path('work/5291_'+path.stem+'_GF_'+str(point)+'.json').write_text(json.dumps(rec,indent=2)+'\n');print(rec,flush=True)
