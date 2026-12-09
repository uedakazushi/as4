from pathlib import Path
import json,struct,time,hashlib
from flint import nmod_mat
start=time.monotonic();prime=1013;k=45;ki=pow(k,-1,prime);s=(k+2)*(2*k+1)*ki%prime;q=(k+2)**3*ki%prime;u=(k+1)**2*ki%prime;assert(k*k+1)%prime==0 and u==2
p=Path('work/double_generic_necessity_exact_replay/fresh_original.bin');data=p.read_bytes();assert struct.unpack_from('<IIII',data)==(0x4153344B,0,1665,2);pos=16;keys=[];cols=[];rows=set();powers={}
for j in range(1667):
 key,nr=struct.unpack_from('<II',data,pos);pos+=8;col={}
 for _ in range(nr):
  row,nn=struct.unpack_from('<QI',data,pos);pos+=12;rows.add(row);value=0
  for _ in range(nn):
   ex,nc=struct.unpack_from('<II',data,pos);pos+=8;c=int(data[pos:pos+nc]);pos+=nc
   if ex not in powers:powers[ex]=pow(s,ex&255,prime)*pow(q,(ex>>8)&255,prime)*pow(u,(ex>>16)&255,prime)%prime
   value+=c*powers[ex]
  col[row]=value%prime
 cols.append(col);keys.append(key)
assert pos==len(data);rows=sorted(rows);A=[[col.get(r,0)for r in rows]for col in cols]
sr=nmod_mat(A[:1665],prime).rank();r1=nmod_mat(A[:1665]+[A[1665]],prime).rank();r2=nmod_mat(A[:1665]+[A[1666]],prime).rank();r12=nmod_mat(A,prime).rank()
report={'status':'FINITE_PRIME_FULL_ORIGINAL_K2PLUS1_SOURCE_RANK_CONTROL_ONLY','prime':prime,'k':k,'invariants_s_q_u':[s,q,u],'source_sha256':hashlib.sha256(data).hexdigest(),'all1665_original_source_rank':sr,'with_PL1_rank':r1,'with_PL2_rank':r2,'with_both_rank':r12,'all_rows':len(rows),'selected304_residual_prior_rank':291,'selected304_plus_both_prior_rank':292,'scope':'Full1665 Q*quadratic/all495Pf8 source pointcontrol, not characteristic-zero necessity or candidate proof. Extra source rows versus oldselected304 can matter at specialcoefficients.','seconds':time.monotonic()-start}
Path('work/6119_full_original_k2plus1_point_ranks.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
