"""Exact global residual replay, target-streaming and row-streaming to bound memory.

Same QQ[s,q,u] identities as4184; no modular zero or reconstructed subset
is accepted as proof. This is residual membership only: fresh source export,
invariant descent and the original prefix replay remain separate obligations.
"""
from pathlib import Path
import struct,json,time,gzip,hashlib,argparse,gc
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq

def verify(binary,proposal,out):
 st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('s','q','u'));Z=ctx.constant(0);O=ctx.constant(1)
 with Path(binary).open('rb') as stream:
  def read(n):
   data=stream.read(n)
   if len(data)!=n:raise ValueError('Truncated source binary')
   return data
  def r32():return struct.unpack('<I',read(4))[0]
  magic,n,nrows,nt=[r32() for _ in range(4)];assert magic==0x41533447 and n and nt;keys=[r32() for _ in range(n+nt)];assert len(set(keys))==len(keys);minorrows=[struct.unpack('<Q',read(8))[0] for _ in range(n)];assert len(set(minorrows))==n;cols=[];rows=set()
  for j in range(n+nt):
   col={}
   for k in range(r32()):
    row,nc=struct.unpack('<QI',read(12));dd={};assert row not in col
    for a in range(nc):
     ex=r32();length=r32();co=int(read(length));assert ex>>24==0;mon=(ex&255,(ex>>8)&255,(ex>>16)&255);assert mon not in dd;dd[mon]=fmpq(co)
    col[row]=ctx.from_dict(dd);rows.add(row)
   cols.append(col)
   if j%25==0:print('QQ_GLOBAL_STREAM_SOURCE_COLUMN',j,time.monotonic()-st,flush=True)
  assert not stream.read(1)
 assert len(rows)==nrows and set(minorrows)<=rows;rows=sorted(rows);byrow={row:[] for row in rows}
 for j,col in enumerate(cols[:n]):
  for row,p in col.items():byrow[row].append((j,p))
 source_sha=hashlib.file_digest(Path(binary).open('rb'),'sha256').hexdigest();records=[];total=0
 with Path(proposal).open('r') as stream:
  for target in range(nt):
   fs=[]
   while len(fs)<n:
    line=stream.readline()
    if not line:raise AssertionError('Fewer than n*nt rational functions')
    line=line.strip().removesuffix(';')
    if not line:continue
    if ')/(' in line:
     aa,bb=line.split(')/(',1);assert aa.startswith('(') and bb.endswith(')');num,den=fmpq_mpoly(aa[1:],ctx),fmpq_mpoly(bb[:-1],ctx)
    else:num,den=fmpq_mpoly(line,ctx),O
    assert den;fs.append((num,den));total+=1
    if len(fs)%25==0:print('QQ_GLOBAL_STREAM_PARSED',target,len(fs),time.monotonic()-st,flush=True)
   D=O
   for i,(num,den) in enumerate(fs):
    D=D*(den//D.gcd(den))
    if i%15==0:print('QQ_GLOBAL_STREAM_DENOMINATOR_LCM',target,i,list(map(int,D.degrees())),len(D),time.monotonic()-st,flush=True)
   assert D;D=D/D.leading_coefficient();cleared=[num*(D//den) for num,den in fs];fs.clear();gc.collect();print('QQ_GLOBAL_STREAM_ALL_NUMERATORS_CLEARED',target,time.monotonic()-st,flush=True)
   for ri,row in enumerate(rows):
    acc=-D*cols[n+target].get(row,Z)
    for j,p in byrow[row]:acc=acc+cleared[j]*p
    if acc:raise AssertionError('QQ_GLOBAL_EXACT_IDENTITY_REJECTED target='+str(target)+' row='+str(row)+' nonzero_terms='+str(len(acc)))
    if ri%20==0:print('QQ_GLOBAL_STREAM_EXACT_ROW_PASS',target,ri,len(rows),time.monotonic()-st,flush=True)
   path=Path(str(out)+'.target'+str(target)+'.literal.json.gz')
   with path.open('wb') as raw,gzip.GzipFile(fileobj=raw,mode='wb',filename='',compresslevel=3,mtime=0) as zipped:
    def write(s):zipped.write(s.encode())
    write('{"target_key":'+str(keys[n+target])+',"common_denominator":'+json.dumps(str(D))+',"cleared_residual_source_numerators":[')
    for j,p in enumerate(cleared):
     if j:write(',')
     write(json.dumps(str(p)))
    write('],"all_rows_checked":'+str(nrows)+'}')
   record={'target_key':keys[n+target],'all_rows_checked':nrows,'common_denominator_degrees':list(map(int,D.degrees())),'common_denominator_terms':len(D),'cleared_numerator_term_counts':[len(p) for p in cleared],'literal_path':str(path),'literal_bytes':path.stat().st_size,'literal_sha256':hashlib.file_digest(path.open('rb'),'sha256').hexdigest()};records.append(record);Path(str(out)+'.progress.json').write_text(json.dumps({'status':'PARTIAL_EXACT_RESIDUAL_TARGETS_ONLY_NOT_ORIGINAL_SOURCE_PROOF','verified_targets':records,'seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_QQ_GLOBAL_STREAM_ALL_RESIDUAL_ROWS',keys[n+target],nrows,time.monotonic()-st,flush=True);del cleared,D;gc.collect()
  assert not any(line.strip() for line in stream),'More than n*nt rational functions'
 assert total==n*nt
 report={'status':'PASS_EXACT_QQ_S_Q_U_RESIDUAL_MEMBERSHIPS_STREAMED','scope':'All original residual rows exact over QQ[s,q,u]. Fresh source export, invariant descent and original prefix replay still required before original-ideal membership.','source_basis_keys':keys[:n],'target_keys':keys[n:],'minor_rows':minorrows,'all_rows_checked':nrows,'records':records,'binary_sha256':source_sha,'proposal_sha256':hashlib.file_digest(Path(proposal).open('rb'),'sha256').hexdigest(),'seconds':time.monotonic()-st};Path(str(out)+'.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True);return report
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('binary');p.add_argument('proposal');p.add_argument('out');a=p.parse_args();verify(a.binary,a.proposal,a.out)
