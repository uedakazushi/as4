from pathlib import Path
import io,struct,json
f=io.BytesIO(Path('work/4412_full_homogeneous_M4.bin').read_bytes());r32=lambda:struct.unpack('<I',f.read(4))[0];r64=lambda:struct.unpack('<Q',f.read(8))[0];magic,_,ns,nt=[r32()for _ in range(4)];assert magic==0x4153344B and ns==915
basis=json.load(open('work/4413_full_augmented_basis.json'));base=set(basis['basis_monomial_keys']);targetrows=[r for r in basis['row_keys']if r not in base];p=Path('work/4422_projected_full_M4.bin')
with p.open('wb')as out:
 out.write(struct.pack('<IIII',magic,0,ns,len(targetrows)))
 for j in range(ns+nt):
  key,n=r32(),r32();entries=[]
  for _ in range(n):
   start=f.tell();row,nn=r64(),r32()
   for _ in range(nn):
    e,ln=r32(),r32();f.read(ln)
   if row not in base:entries.append(f.getvalue()[start:f.tell()])
  if j<ns:out.write(struct.pack('<II',key,len(entries)));out.write(b''.join(entries))
 for j,row in enumerate(targetrows):out.write(struct.pack('<IIQIII',10000+j,1,row,1,0,1));out.write(b'1')
assert not f.read();print('EXPORTED_PROJECTED_FULL',p.stat().st_size)
