from pathlib import Path
import json,mmap,struct,time
st=time.monotonic();keep=set(json.load(open('work/3528_universal_source_precondition_report.json'))['remaining_source_keys']);src=Path('work/3544_raw_Pf_linear_and_quadric_targets.bin');dest=Path('work/3562_preconditioned_quadric_targets.bin')
with src.open('rb')as inp,mmap.mmap(inp.fileno(),0,access=mmap.ACCESS_READ)as mm,dest.open('wb')as out:
 magic,p,ns,nt=struct.unpack_from('<IIII',mm,0);out.write(struct.pack('<IIII',magic,p,len(keep),nt));pos=16;nn=0
 for j in range(ns+nt):
  start=pos;key,n=struct.unpack_from('<II',mm,pos);pos+=8
  for _ in range(n):count=struct.unpack_from('<I',mm,pos+8)[0];pos+=12+8*count
  if j>=ns or key in keep:out.write(mm[start:pos]);nn+=1
 assert nn==len(keep)+nt and pos==len(mm)
print('PRECONDITIONED_EXPORT',len(keep),nt,dest.stat().st_size,time.monotonic()-st,flush=True)
