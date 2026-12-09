from pathlib import Path
import struct
raw=memoryview(Path('work/3818_axis_M5_QQ.bin').read_bytes());pos=0

def get(fmt):
 global pos
 v=struct.unpack_from(fmt,raw,pos);pos+=struct.calcsize(fmt);return v
magic,p,ns,nt=get('<IIII');assert ns==2970 and nt==3
with Path('work/3842_axis_M5_V4_QQ.bin').open('wb')as out:
 out.write(struct.pack('<IIII',magic,p,ns,nt))
 for col in range(ns+nt):
  begin=pos;key,count=get('<II')
  if col>=ns:out.write(struct.pack('<II',key,count))
  for _ in range(count):
   row,n=get('<QI');start=pos;pos+=20*n
   if col>=ns:
    assert(row>>44)&15;out.write(struct.pack('<QI',row-(1<<44)+(1<<16),n));out.write(raw[start:pos])
  if col<ns:out.write(raw[begin:pos])
assert pos==len(raw)
# Combine the already validated exact state export and elimination history export.
a=Path('work/3828_exact_axis_prefix_export.cpp').read_text();export=a[a.index(' std::vector<uint32_t> allkeys'):a.index(' bool zero=true;')];b=Path('work/3832_exact_axis_history.cpp').read_text();b=b.replace(' bool zero=true;',export+' bool zero=true;');Path('work/3842_exact_axis_V4_prefix.cpp').write_text(b)
print('V4_ORIGINAL_TARGET_SWAP_AND_EXACT_HISTORY_STATE_CPP_READY',flush=True)
