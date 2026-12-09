from pathlib import Path
import struct
raw=memoryview(Path('work/3845_double_boundary_ZZ.bin').read_bytes());pos=16;magic,_,ns,nt=struct.unpack_from('<IIII',raw,0);cols=[]
for _ in range(ns+nt):
 start=pos;key,count=struct.unpack_from('<II',raw,pos);pos+=8
 for _ in range(count):row,n=struct.unpack_from('<QI',raw,pos);pos+=12+8*n
 cols.append(raw[start:pos].tobytes())
assert pos==len(raw)
with Path('work/3848_double_boundary_reverse_ZZ.bin').open('wb')as out:
 out.write(struct.pack('<IIII',magic,0,ns,nt))
 for col in list(reversed(cols[:ns]))+cols[ns:]:out.write(col)
print('DELIBERATE_REVERSE_SOURCE_ORDER_READY',ns,nt,flush=True)
