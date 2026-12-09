from pathlib import Path
import struct,json,time,hashlib
st=time.monotonic();paths=[Path('work/4176_global_invariant_QQ_third_state.bin'),Path('work/4186_fresh_all828_QQ_state.bin')];files=[p.open('rb')for p in paths]
def rd(f,n):
 b=f.read(n);assert len(b)==n;return b
def r32(f):return struct.unpack('<I',rd(f,4))[0]
def header(f):return tuple(r32(f)for _ in range(4))
h=[header(f)for f in files];assert h[0]==h[1]==(0x4153344B,0,837,2)
def col(f):
 key,n=r32(f),r32(f);d={}
 for i in range(n):
  row=struct.unpack('<Q',rd(f,8))[0];nn=r32(f);terms=[]
  for j in range(nn):
   ex=r32(f);length=r32(f);co=rd(f,length);terms.append((ex,co))
  assert row not in d;d[row]=tuple(terms)
 return key,d
for i in range(839):
 a,b=[col(f)for f in files];assert a==b,('FRESH_ALL828_VS_STAGED_STATE_MISMATCH',i,a[0],b[0])
 if i%150==0:print('ALL828_FRESH_VS_STAGED_LITERAL_COLUMN_MATCH',i,time.monotonic()-st,flush=True)
assert all(not f.read(1)for f in files)
r={'status':'PASS_ALL828_FRESH_QQ_PREFIX_EQUALS_STAGED_PREFIX_LITERAL_ALL_COLUMNS','source_columns':837,'target_columns':2,'pivots':828,'target_rows':[477,485],'limitations':'Prefix only, targets not zero; no original membership proof.', 'states':[{'path':str(p),'bytes':p.stat().st_size,'sha256':hashlib.file_digest(p.open('rb'),'sha256').hexdigest()}for p in paths],'seconds':time.monotonic()-st};Path('work/4188_compare_QQ_prefix_states.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
