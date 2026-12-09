"""Project M4 generators away from eight specified quartic representatives."""
from pathlib import Path
import io,struct,itertools,hashlib

def project_quartic_sources(path,output,basis):
 basis=list(map(int,basis));assert len(basis)==len(set(basis))==8
 full=set()
 for ix in itertools.combinations_with_replacement(range(7),4):full.add(sum(1<<(4*j)for j in ix))
 assert len(full)==210 and set(basis)<=full and all(((r>>24)&15)>0 for r in basis)
 rows=sorted(full-set(basis));assert len(rows)==202
 f=io.BytesIO(Path(path).read_bytes());r32=lambda:struct.unpack('<I',f.read(4))[0];r64=lambda:struct.unpack('<Q',f.read(8))[0]
 magic,_,ns,nt=[r32()for _ in range(4)];assert magic==0x4153344B and ns==915 and nt==7;out=Path(output);present=set()
 with out.open('wb')as g:
  g.write(struct.pack('<IIII',magic,0,ns,len(rows)))
  for j in range(ns+nt):
   key,n=r32(),r32();entries=[]
   for _ in range(n):
    start=f.tell();row,nn=r64(),r32();assert row in full
    for _ in range(nn):
     e,ln=r32(),r32();assert e<256;co=f.read(ln);assert len(co)==ln
    if j<ns:present.add(row)
    if row not in basis:entries.append(f.getbuffer()[start:f.tell()].tobytes())
   if j<ns:g.write(struct.pack('<II',key,len(entries)));g.write(b''.join(entries))
  for j,row in enumerate(rows):g.write(struct.pack('<IIQIII',10000+j,1,row,1,0,1));g.write(b'1')
 assert not f.read() and present==full
 return {'original_source_columns':ns,'quartic_rows':210,'projected_rows':202,'basis_keys':basis,'all_representatives_divisible_by_U8':True,'projected_binary_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'bytes':out.stat().st_size}
