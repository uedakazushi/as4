"""Diagnostic scalar replay of literal unitizer events and Gaussian pivots.
No factorized polynomial arithmetic is imported. Not a char0 proof.
"""
from pathlib import Path
from fractions import Fraction
import gzip,json,struct,sys,time,hashlib
started=time.monotonic();result,out=sys.argv[1:3];p=1000000007;k=5;t=7
sf=[k,t,t-2,t-4,k*k-k*t+2*k+1,k-1,k+1,(k+5)*t-6*k+6,(5*k+1)*t+6*k-6,k-2,2*k-1,k-8,8*k-1];assert all(v%p for v in sf)
unit_cache={};mono_cache={}
def scalar(q,powers):
 q=Fraction(q)
 if powers not in unit_cache:
  z=1
  for u,e in zip(sf,powers):z=z*pow(u,e,p)%p
  unit_cache[powers]=z
 return q.numerator*pow(q.denominator,-1,p)%p*unit_cache[powers]%p
def read(path):
 raw=Path(path).read_bytes();compressed_sha=hashlib.sha256(raw).hexdigest()
 if raw[:2]==b'\x1f\x8b':raw=gzip.decompress(raw)
 magic,zero,ns,nt=struct.unpack_from('<IIII',raw);assert (magic==0x41533455 and zero==0)or(magic==0x41533456 and zero in [11,13]);units=9 if magic==0x41533455 else zero
 at=16;cols={};keys=[];negative=None
 for j in range(ns+nt):
  key,nr=struct.unpack_from('<II',raw,at);at+=8;col={};keys.append(key)
  for _ in range(nr):
   word,nq=struct.unpack_from('<QI',raw,at);at+=12;q=raw[at:at+nq].decode();at+=nq;ex=struct.unpack_from('<'+str(units)+'q',raw,at);at+=8*units;scale=scalar(q,ex)
   nn=struct.unpack_from('<I',raw,at)[0];at+=4;v=0
   for _ in range(nn):
    e,nc=struct.unpack_from('<II',raw,at);at+=8;c=int(raw[at:at+nc]);at+=nc;assert e>>16==0
    if e not in mono_cache:mono_cache[e]=pow(k,e&255,p)*pow(t,e>>8,p)%p
    v=(v+c*mono_cache[e])%p
    if j==ns and negative is None:negative=dict(key=key,word_row=word,packed_parameter_exponent=e,original_integer_coefficient=str(c),changed_integer_coefficient=str(c+1),evaluation_delta=scale*mono_cache[e]%p)
   v=v*scale%p
   if v:col[word]=v
  cols[key]=col
 assert at==len(raw)
 return ns,nt,keys,cols,negative,compressed_sha,hashlib.sha256(raw).hexdigest()

from flint import nmod_mat
ns,nt,keys,cols,negative,file_sha,clear_sha=read(result);allrows=sorted({r for c in cols.values()for r in c});groups={};zero_rows=[];fullrows=[]
for row in allrows:
 values=tuple(cols[key].get(row,0)for key in keys);fullrows.append(values);first=next((v for v in values if v),None)
 if first is None:zero_rows.append(row);continue
 inverse=pow(first,-1,p);normalized=tuple(v*inverse%p for v in values);groups.setdefault(normalized,[]).append(row)
candidates=[rows for rows in groups.values()if len(rows)>1]
lines=[str(len(candidates))]
for rows in candidates:lines.append(' '.join(map(str,[len(rows),*rows])))
Path(out+'_groups.txt').write_text('\n'.join(lines)+'\n')
with gzip.open(out+'_finite_matrix.json.gz','wt',compresslevel=1)as f:json.dump(dict(prime=p,kappa=k,tau=t,source_count=ns,target_count=nt,keys=keys,word_rows=allrows,row_values=fullrows),f,separators=(',',':'))
source_rank=nmod_mat([list(v[:ns])for v in fullrows],p).rank();augmented_rank=nmod_mat([list(v)for v in fullrows],p).rank()
r=dict(status='FINITE_PROJECTIVE_ROW_GROUP_CANDIDATES_ONLY_NOT_CHAR0_IDENTITIES',input=result,input_sha256=file_sha,input_uncompressed_sha256=clear_sha,prime=p,kappa=k,tau=t,source_columns=ns,target_columns=nt,word_rows=len(allrows),finite_source_rank_diagnostic_only=source_rank,finite_augmented_rank_diagnostic_only=augmented_rank,proportional_row_groups=candidates,total_candidate_rows=sum(map(len,candidates)),all_zero_evaluated_rows=zero_rows,seconds=time.monotonic()-started,scope='Candidate discovery only. Each actual row identity must be checked in QQ[k,tau,SF^-1], and a unit coefficient on a deleted row must be proved. Finite ranks are not char0 upper bounds.')
Path(out+'.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],'groups',len(candidates),'candidate_rows',r['total_candidate_rows'],'ranks',source_rank,augmented_rank,'seconds',r['seconds'],flush=True)
