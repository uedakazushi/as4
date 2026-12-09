"""Finite guide for an exact subsequent replay, not a QQ rank assertion."""
from pathlib import Path
import hashlib,json,struct,sys,time
from flint import nmod_mat
start=time.monotonic();path=Path(sys.argv[1]);out=Path(sys.argv[2]);data=path.read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',data);assert magic==0x4153344B and nt==3
at=16;keys=[];records=[];cols=[];rows=set();prime=1000000007
for j in range(ns+nt):
 key,nr=struct.unpack_from('<II',data,at);at+=8;begin=at;col={}
 for _ in range(nr):
  row,nn=struct.unpack_from('<QI',data,at);at+=12;assert nn==1
  e,nc=struct.unpack_from('<II',data,at);at+=8;c=int(data[at:at+nc]);at+=nc;assert e==0;col[row]=c%prime;rows.add(row)
 keys.append(key);cols.append(col);records.append(struct.pack('<I',nr)+data[begin:at])
assert at==len(data);rows=sorted(rows);order=sorted(range(ns),key=lambda j:len(cols[j]))
R,rank=nmod_mat([[cols[j].get(r,0)for j in order]for r in rows],prime).rref()
selected=[order[next(j for j in range(ns)if R[i,j])]for i in range(rank)]
T,r2=nmod_mat([[cols[j].get(r,0)for r in rows]for j in selected],prime).rref();assert rank==r2
minor=[rows[next(j for j in range(len(rows))if T[i,j])]for i in range(rank)]
included=selected+list(range(ns,ns+nt));outkeys=[keys[j]for j in included]
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,rank,len(rows),nt));f.write(struct.pack('<'+'I'*len(outkeys),*outkeys));f.write(struct.pack('<'+'Q'*rank,*minor))
 for j in included:f.write(records[j])
report={'status':'FINITE_GUIDED_CONSTANT_ACTUAL_FRAME_ONLY_NOT_NECESSITY','input_path':str(path),'input_sha256':hashlib.sha256(data).hexdigest(),'sources':rank,'all_rows':len(rows),'matrix_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'seconds':time.monotonic()-start}
Path(str(out)+'.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
