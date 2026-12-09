"""Recover the exact original708 subsystem after its prescribed pivots."""
from pathlib import Path
import hashlib,json,struct
path=Path('work/6634_full_H_inherit_258_residual.bin');data=path.read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',data);assert magic==0x4153344B and nt==3;at=16;records=[];sourcecount=0
for j in range(ns+nt):
 begin=at;key,nr=struct.unpack_from('<II',data,at);at+=8
 for _ in range(nr):
  w,n=struct.unpack_from('<QI',data,at);at+=12
  for _ in range(n):e,nc=struct.unpack_from('<II',data,at);at+=8+nc
 if key<20000:
  records.append(data[begin:at]);sourcecount+=j<ns
assert at==len(data)and sourcecount==450 and len(records)==453
out=Path('work/6614_H_708_parallel_unit_prefix_residual.bin');out.write_bytes(struct.pack('<IIII',magic,0,450,3)+b''.join(records))
report={'status':'EXACT_BARE708_SUBSYSTEM_AFTER_SHARED_258_PIVOTS_EXTRACTED','source_sha256':hashlib.sha256(data).hexdigest(),'output_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'source_count':450,'targets':3}
Path('work/6677_extract_bare_H_residual.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
