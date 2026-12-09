"""Diagnostic scalar replay of literal unitizer events and Gaussian pivots.
No factorized polynomial arithmetic is imported. Not a char0 proof.
"""
from pathlib import Path
from fractions import Fraction
import gzip,json,struct,sys,time,hashlib
started=time.monotonic();source,result,prefix,out=sys.argv[1:5];p=1000000007;k=5;t=7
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
ns,nt,keys,cols,_,source_sha,source_clear_sha=read(source);print('SOURCE_SCALARS_LOADED',len(cols),time.monotonic()-started,flush=True)
_,rnt,rkeys,expected,negative,result_sha,result_clear_sha=read(result);assert nt==rnt;print('RESULT_SCALARS_LOADED',len(expected),time.monotonic()-started,flush=True)

# Independent finite replay of INITIAL augmented row identities, before all column operations.
import re
row_ops=[]
for path in Path(prefix).parent.glob(Path(prefix).name+'_row_projection_*_applied.json'):
 d=json.loads(path.read_text());assert d['before_completed_pivots']==0;d['record_path']=str(path);row_ops.append(d)
row_ops.sort(key=lambda x:x['literal_relation_index']);parsed_files={}
def polynomial_value(text):
 out=0
 for term in re.findall(r'[+-]?[^+-]+',text):
  c=-1 if term.startswith('-')else 1;ek=et=0
  for fac in term.lstrip('+-').split('*'):
   if fac=='k':ek+=1
   elif fac.startswith('k^'):ek+=int(fac[2:])
   elif fac=='tau':et+=1
   elif fac.startswith('tau^'):et+=int(fac[4:])
   else:c*=int(fac)
  out=(out+c*pow(k,ek,p)*pow(t,et,p))%p
 return out
for op in row_ops:
 file=op['literal_file']
 if file not in parsed_files:
  vals=Path(file).read_text().split();ng=int(vals[0]);at=1;rels=[]
  for _ in range(ng):
   n=int(vals[at]);drop=int(vals[at+1]);at+=2;weights=[]
   for _ in range(n-1):
    word=int(vals[at]);q=vals[at+1];num=vals[at+2];ep=tuple(map(int,vals[at+3:at+16]));at+=16;weights.append((word,polynomial_value(num)*scalar(q,ep)%p))
   rels.append((drop,weights))
  assert at==len(vals);parsed_files[file]=rels
 drop,weights=parsed_files[file][op['literal_relation_index']];assert drop==op['deleted_row'];assert op['all_augmented_columns_independent_ZZ_checked']==len(cols)
 for key,col in cols.items():
  predicted=sum(rho*col.get(word,0)for word,rho in weights)%p;assert col.get(drop,0)==predicted,('INITIAL_ROW_RELATION_FINITE_FAILED',key,drop)
  if key==op['negative_target_key']:assert(col.get(drop,0)+1)%p!=predicted
 for col in cols.values():col.pop(drop,None)
values=list(map(int,Path(prefix+'_pivots.txt').read_text().split()));_,npivots=values[:2];assert len(values)==2+2*npivots
events=[]
for path in Path(prefix).parent.glob(Path(prefix).name+'_unitizer_*_applied.json'):
 d=json.loads(path.read_text());d['record_path']=str(path);events.append(d)
events.sort(key=lambda d:d['completion_event_index']);assert [d['completion_event_index']for d in events]==list(range(len(events)))
by_step={}
for d in events:by_step.setdefault(d['before_completed_pivots'],[]).append(d)
for step in range(npivots+1):
 for d in by_step.get(step,[]):
  vals=Path(d['weight_file']).read_text().split();count,word,monomial,n=map(int,vals[:4]);assert count==1;at=4;combined={};dest_scalar=None;units=(len(vals)-4)//n-2;assert units in [9,11,13]and len(vals)==4+n*(units+2)
  for _ in range(n):
   key=int(vals[at]);q=vals[at+1];powers=tuple(map(int,vals[at+2:at+2+units]));at+=2+units;alpha=scalar(q,powers);assert alpha and key in cols
   if key==d['destination_key']:assert dest_scalar is None;dest_scalar=alpha
   for r,v in cols[key].items():
    new=(combined.get(r,0)+alpha*v)%p
    if new:combined[r]=new
    else:combined.pop(r,None)
  assert at==len(vals)and dest_scalar
  wanted=pow(k,monomial&255,p)*pow(t,monomial>>8,p)%p;assert combined.get(word,0)==wanted
  cols[d['destination_key']]=combined
 if step==npivots:break
 key,word=values[2+2*step:4+2*step];assert key in cols and cols[key].get(word,0)
 pivot=cols.pop(key);iv=pow(pivot[word],-1,p);pivot={r:v*iv%p for r,v in pivot.items()}
 for c in cols.values():
  a=c.get(word,0)
  if not a:continue
  for r,v in pivot.items():
   new=(c.get(r,0)-a*v)%p
   if new:c[r]=new
   else:c.pop(r,None)
 assert all(word not in c for c in cols.values())
assert all(cols[key]==expected[key]for key in rkeys),'ACTUAL_ALL_RESIDUAL_VALUES_MISMATCH'
assert all(key in rkeys or not col for key,col in cols.items()),'NONZERO_SOURCE_DROPPED'
assert negative and negative['evaluation_delta'];key=negative['key'];row=negative['word_row'];assert(expected[key].get(row,0)+negative['evaluation_delta'])%p!=cols[key].get(row,0)
from flint import nmod_mat
allrows=sorted({row for col in expected.values()for row in col});source_keys=rkeys[:-nt];source_rank=nmod_mat([[expected[key].get(row,0)for key in source_keys]for row in allrows],p).rank();augmented_rank=nmod_mat([[expected[key].get(row,0)for key in rkeys]for row in allrows],p).rank()
print('FINITE_RANK_DIAGNOSTIC_ONLY',source_rank,augmented_rank,'word_rows',len(allrows),flush=True)
r=dict(status='PASS_INDEPENDENT_FINITE_INITIAL_ROW_PROJECTIONS_COLUMN_COMPLETIONS_PIVOTS_AND_ALL_RESIDUAL_VALUES_DIAGNOSTIC_ONLY',prime=p,kappa=k,tau=t,finite_source_rank_diagnostic_only=source_rank,finite_augmented_rank_diagnostic_only=augmented_rank,finite_word_rows=len(allrows),rank_is_NOT_a_char0_upper_bound=True,source=source,source_file_sha256=source_sha,source_uncompressed_sha256=source_clear_sha,result=result,result_file_sha256=result_sha,result_uncompressed_sha256=result_clear_sha,pivots=npivots,completion_events=len(events),initial_row_projections=len(row_ops),initial_row_relation_files_sha256={f:hashlib.sha256(Path(f).read_bytes()).hexdigest()for f in parsed_files},all_residual_columns_checked=len(rkeys),all_source_and_target_values_match_without_projective_rescaling=True,actual_target_integer_coefficient_plus_one_rejected=negative,scope='Independent finite scalar trace diagnostic only, not characteristic-zero membership, necessity, a rank upper bound, or classification.',seconds=time.monotonic()-started)
Path(out+'.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],len(events),npivots,len(rkeys),r['seconds'],flush=True)
