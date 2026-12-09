"""Verify rational-function proposals in every QQ[s,q,u] row, including nonminor rows."""
from pathlib import Path
import struct,json,time,gzip,hashlib,argparse
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq

def verify(binary,proposal,out):
 st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('s','q','u'));Z=ctx.constant(0);O=ctx.constant(1)
 with Path(binary).open('rb')as f:
  def read(n):
   b=f.read(n)
   if len(b)!=n:raise ValueError('Truncated matrix input')
   return b
  def r32():return struct.unpack('<I',read(4))[0]
  magic,n,nrows,nt=[r32()for _ in range(4)];assert magic==0x41533447 and n and nt
  keys=[r32()for _ in range(n+nt)];assert len(set(keys))==len(keys)
  minorrows=[struct.unpack('<Q',read(8))[0]for _ in range(n)];assert len(set(minorrows))==n
  cols=[];rows=set()
  for j in range(n+nt):
   col={}
   for k in range(r32()):
    row,nc=struct.unpack('<QI',read(12));dd={};assert row not in col
    for a in range(nc):
     ex=r32();length=r32();co=int(read(length));assert ex>>24==0
     m=(ex&255,(ex>>8)&255,(ex>>16)&255);assert m not in dd
     dd[m]=fmpq(co)
    col[row]=ctx.from_dict(dd);rows.add(row)
   cols.append(col)
   if j%50==0:print('QQ_GLOBAL_RESIDUAL_INPUT_COLUMN',j,time.monotonic()-st,flush=True)
  assert not f.read(1)
 assert len(rows)==nrows and set(minorrows)<=rows
 fs=[]
 for ss in Path(proposal).read_text().splitlines():
  ss=ss.strip().removesuffix(';')
  if not ss:continue
  if ')/('in ss:
   aa,bb=ss.split(')/(',1);assert aa.startswith('(')and bb.endswith(')')
   num,den=fmpq_mpoly(aa[1:],ctx),fmpq_mpoly(bb[:-1],ctx)
  else:num,den=fmpq_mpoly(ss,ctx),O
  assert den;fs.append((num,den))
 assert len(fs)==n*nt
 print('QQ_GLOBAL_ALL_FUNCTIONS_PARSED',len(fs),time.monotonic()-st,flush=True)
 records=[]
 for target in range(nt):
  cc=fs[n*target:n*(target+1)];D=O
  for i,(num,den)in enumerate(cc):
   D*=den//D.gcd(den)
   if i%30==0:print('QQ_GLOBAL_DENOMINATOR_LCM',target,i,D.degrees(),len(D),time.monotonic()-st,flush=True)
  assert D;D/=D.leading_coefficient();cleared=[num*(D//den)for num,den in cc]
  acc={row:-D*cols[n+target].get(row,Z)for row in rows}
  for i,(col,mul)in enumerate(zip(cols[:n],cleared)):
   for row,q in col.items():acc[row]+=mul*q
   if i%25==0:print('QQ_GLOBAL_ALLROW_ACCUMULATE',target,i,time.monotonic()-st,flush=True)
  bad=[r for r,v in acc.items()if v]
  if bad:raise AssertionError('QQ_GLOBAL_LITERAL_IDENTITY_REJECTED rows='+str(bad[:8]))
  records.append({'target_key':keys[n+target],'common_denominator':str(D),'cleared_residual_source_numerators':list(map(str,cleared)),'all_rows_checked':len(rows),'denominator_degrees':list(map(int,D.degrees()))})
  print('PASS_QQ_GLOBAL_ALL_RESIDUAL_ROWS',keys[n+target],len(rows),time.monotonic()-st,flush=True)
 report={'status':'PASS_EXACT_QQ_S_Q_U_RESIDUAL_MEMBERSHIPS','scope':'Residual identities only. Requires independent exact source export, invariant descent and prefix replay for original ideal membership.','source_basis_keys':keys[:n],'target_keys':keys[n:],'minor_rows':minorrows,'records':records,'binary_sha256':hashlib.file_digest(Path(binary).open('rb'),'sha256').hexdigest(),'proposal_sha256':hashlib.file_digest(Path(proposal).open('rb'),'sha256').hexdigest(),'seconds':time.monotonic()-st}
 Path(str(out)+'.literal.json.gz').write_bytes(gzip.compress(json.dumps(report,separators=(',',':')).encode(),mtime=0))
 Path(str(out)+'.json').write_text(json.dumps({k:v for k,v in report.items()if k!='records'}|{'all_rows_checked':[r['all_rows_checked']for r in records],'denominator_degrees':[r['denominator_degrees']for r in records]},indent=2)+'\n')
 return report
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('binary');p.add_argument('proposal');p.add_argument('out');a=p.parse_args();verify(a.binary,a.proposal,a.out)
