from pathlib import Path
import struct,json,time,sys,hashlib
from flint import nmod_mat,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();before,after,prefix=sys.argv[1:4];prime=1000000007
def read(path,k,t):
 raw=Path(path).read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic in [0x4153344B,0x4153344D];pos=16;columns=[];target=[];kp={};tp={};keys=[]
 for j in range(ns+nt):
  key,nr=struct.unpack_from('<II',raw,pos);pos+=8;keys.append(key);col={};exact={}
  for _ in range(nr):
   row,nn=struct.unpack_from('<QI',raw,pos);pos+=12;v=0;dd={}
   for _ in range(nn):
    if magic==0x4153344B:ex,nc=struct.unpack_from('<II',raw,pos);pos+=8;assert ex>>16==0;a,b=ex&255,ex>>8
    else:a,b,nc=struct.unpack_from('<III',raw,pos);pos+=12
    c=int(raw[pos:pos+nc]);pos+=nc
    if a not in kp:kp[a]=pow(k,a,prime)
    if b not in tp:tp[b]=pow(t,b,prime)
    v=(v+c*kp[a]*tp[b])%prime
    if j>=ns:assert(a,b)not in dd;dd[(a,b)]=str(c)
   if v:col[row]=v
   if j>=ns:exact[row]=sorted((a,b,c)for(a,b),c in dd.items())
  columns.append(col)
  if j>=ns:target.append((key,exact))
 assert pos==len(raw);return ns,columns[:ns],target,keys[:ns]
reports=[];target_hash=None
for k,t in [(17,5),(19,7)]:
 ns,A,ta,ka=read(before,k,t);nr,B,tb,kb=read(after,k,t);assert ta==tb,'ACTUAL_TARGET_POLYNOMIALS_CHANGED_IN_PARTIAL_SNAPSHOT'
 canonical=json.dumps(ta,sort_keys=True,separators=(',',':'));target_hash=hashlib.sha256(canonical.encode()).hexdigest()
 rows=sorted(set(r for c in A+B for r in c))
 def rank(cols):return nmod_mat([[c.get(r,0)for c in cols]for r in rows],prime).rank()
 ra=rank(A);rb=rank(B);rc=rank(A+B);assert ra==rb==rc,('SNAPSHOT_SOURCE_FINITE_SPAN_MISMATCH',k,t,ra,rb,rc)
 report={'k':k,'tau':t,'all_word_rows':len(rows),'input_sources':ns,'snapshot_sources':nr,'input_rank':ra,'snapshot_rank':rb,'concatenated_rank':rc,'all_target_polynomials_exactly_unchanged':True,'seconds_total':time.monotonic()-st};reports.append(report);print(report,flush=True)
out={'status':'PASS_EXACT_ALL_TARGET_POLYNOMIALS_UNCHANGED_AND_TWO_INDEPENDENT_FINITE_SOURCE_SPAN_EQUALITIES','input':before,'snapshot':after,'target_canonical_sha256':target_hash,'reports':reports,'scope':'Exact target transport plus finite-point diagnostic for EVERY source column. Not a characteristic-zero membership, source-rank upper bound, or all-closed coefficient proof. Native exact polynomial column operations remain the characteristic-zero construction.','seconds':time.monotonic()-st};Path(prefix+'.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],flush=True)
