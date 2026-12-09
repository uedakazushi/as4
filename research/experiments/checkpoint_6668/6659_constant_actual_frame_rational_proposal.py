"""Exact minor solve proposal; all word rows are checked by a separate ZZ tool."""
from pathlib import Path
import hashlib,json,struct,sys,time
from flint import fmpq_mat
started=time.monotonic();path=Path(sys.argv[1]);prefix=sys.argv[2];data=path.read_bytes();magic,n,nr,nt=struct.unpack_from('<IIII',data);assert magic==0x41533447
at=16;keys=struct.unpack_from('<'+'I'*(n+nt),data,at);at+=4*(n+nt);minor=struct.unpack_from('<'+'Q'*n,data,at);at+=8*n;cols=[]
for j in range(n+nt):
 count=struct.unpack_from('<I',data,at)[0];at+=4;col={}
 for _ in range(count):
  w,nn,e,nc=struct.unpack_from('<QIII',data,at);at+=20;assert nn==1 and e==0;col[w]=int(data[at:at+nc]);at+=nc
 cols.append(col)
assert at==len(data)
A=fmpq_mat([[cols[j].get(w,0)for j in range(n)]for w in minor]);B=fmpq_mat([[cols[n+j].get(w,0)for j in range(nt)]for w in minor]);X=A.solve(B)
assert A*X==B
out=Path(prefix+'.txt')
with out.open('w')as f:
 for target in range(nt):
  for j in range(n):f.write(str(X[j,target])+'\n')
report={'status':'EXACT_QQ_MINOR_SOLUTION_PROPOSAL_ONLY_UNTIL_INDEPENDENT_ALLROW_ZZ_CHECK','matrix_path':str(path),'matrix_sha256':hashlib.sha256(data).hexdigest(),'sources':n,'all_rows':nr,'targets':nt,'proposal_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'seconds':time.monotonic()-started}
Path(prefix+'.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
