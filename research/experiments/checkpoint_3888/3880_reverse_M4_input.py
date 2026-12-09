from pathlib import Path
import struct
f=Path('work/3867_generic_axis_M4_ZZ.bin').open('rb');h=f.read(16);magic,z,ns,nt=struct.unpack('<IIII',h);assert magic==0x4153345A and ns==1170 and nt==1;cols=[]
for _ in range(ns+nt):
 start=f.tell();key,nn=struct.unpack('<II',f.read(8))
 for j in range(nn):
  row,n=struct.unpack('<QI',f.read(12));f.seek(8*n,1)
 end=f.tell();f.seek(start);cols.append(f.read(end-start))
assert not f.read(1);Path('work/3880_reversed_M4_ZZ.bin').write_bytes(h+b''.join(cols[:ns][::-1])+cols[-1]);print('REVERSED_M4_INPUT',ns)
