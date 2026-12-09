from pathlib import Path
import struct,json,time
st=time.monotonic();p=Path('work/3998_t_axis_rational_state.bin');f=p.open('rb');r32=lambda:struct.unpack('<I',f.read(4))[0];magic,pp,ns,nt=[r32()for _ in range(4)];assert magic==0x41533454 and nt==3;weights=[0,2,2,1,0,1,1,0,2,2,1,0];kept=[];target=None;counts={0:0,1:0,2:0};mixed=[]
for j in range(ns+nt):
 key,n=r32(),r32();entries=[];ww=set()
 for k in range(n):
  vk=struct.unpack('<Q',f.read(8))[0];w=sum(((vk>>(4*i))&15)*weights[i]for i in range(12))%3;ww.add(w);buf=struct.pack('<Q',vk)
  for l in range(2):
   sz=r32();s=f.read(sz);assert len(s)==sz;buf+=struct.pack('<I',sz)+s
  entries.append(buf)
 if len(ww)>1:mixed.append(key)
 rec=struct.pack('<II',key,n)+b''.join(entries)
 if j<ns and ww:
  if len(ww)==1:counts[next(iter(ww))]+=1
  if ww=={2}:kept.append(rec)
 if j==ns+1:assert ww=={2};target=rec
assert not mixed and target is not None;out=Path('work/4000_t_axis_weight2_QQ.bin');o=out.open('wb');o.write(struct.pack('<IIII',magic,0,len(kept),1))
for rec in kept+[target]:o.write(rec)
o.close();rep={'status':'EXACT_BLOCK_DIAGONAL_SUPPORT_DECOMPOSITION','source_checkpoint':str(p),'all_columns_single_weight':True,'retained_weight':2,'source_counts_by_weight':counts,'retained_source_count':len(kept),'retained_target':'P*L1','output_bytes':out.stat().st_size,'seconds':time.monotonic()-st};Path('work/4000_weight_filter.json').write_text(json.dumps(rep,indent=2)+'\n');print(rep)
