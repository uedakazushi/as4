from pathlib import Path
import struct,json,sys,time
from flint import nmod_mat
st=time.monotonic();raw=Path(sys.argv[1]).read_bytes();magic,n,nr,nt=struct.unpack_from('<IIII',raw);assert magic==0x41533447;pos=16+4*(n+nt);minor=struct.unpack_from('<'+'Q'*n,raw,pos);pos+=8*n;cols=[];rows=set()
for j in range(n+nt):
 count=struct.unpack_from('<I',raw,pos)[0];pos+=4;col={}
 for _ in range(count):
  r,nn=struct.unpack_from('<QI',raw,pos);pos+=12;dd={}
  for _ in range(nn):
   e,nc=struct.unpack_from('<II',raw,pos);pos+=8;dd[e]=int(raw[pos:pos+nc]);pos+=nc
  col[r]=dd;rows.add(r)
 cols.append(col)
assert pos==len(raw);rows=sorted(rows);prime=1000000007;reports=[]
for at in [5,7,11,13]:
 def ev(col,r):return sum(c*pow(at,e,prime)for e,c in col.get(r,{}).items())%prime
 M=nmod_mat([[ev(c,r)for c in cols[:n]]for r in rows],prime);B=nmod_mat([[ev(c,r)for c in cols[n:]]for r in rows],prime)
 S=nmod_mat([[ev(c,r)for c in cols[:n]]for r in minor],prime);T=nmod_mat([[ev(c,r)for c in cols[n:]]for r in minor],prime);rank=S.rank();report={'k':at,'prime':prime,'n':n,'all_rows':nr,'selected_square_rank':rank}
 if rank==n:
  X=S.solve(T);assert S*X==T;report['all_rows_consistent']=M*X==B
 else:report.update(full_selected_column_rank=M.rank(),augmented_target_rank=nmod_mat([[ev(c,r)for c in cols]for r in rows],prime).rank())
 reports.append(report);print(report,flush=True)
Path(sys.argv[2]).write_text(json.dumps({'status':'FINITE_ALLROW_DIAGNOSTIC_ONLY_NOT_CHAR0_PROOF','reports':reports,'seconds':time.monotonic()-st},indent=2)+'\n')
