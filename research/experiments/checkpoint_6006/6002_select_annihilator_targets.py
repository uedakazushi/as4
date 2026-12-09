from pathlib import Path
import struct,sys,json
source=Path('work/5997_all708_PA0_annihilator.bin');data=source.read_bytes();magic,n,nr,nt=struct.unpack_from('<IIII',data);assert(magic,n,nr,nt)==(0x41533447,466,709,29);pos=16;keys=list(struct.unpack_from('<'+'I'*(n+nt),data,pos));pos+=4*(n+nt);minor=data[pos:pos+8*n];pos+=8*n;cols=[]
for j in range(n+nt):
 start=pos;count=struct.unpack_from('<I',data,pos)[0];pos+=4
 for i in range(count):
  row,terms=struct.unpack_from('<QI',data,pos);pos+=12
  for h in range(terms):
   e,ln=struct.unpack_from('<II',data,pos);pos+=8+ln
 cols.append(data[start:pos])
assert pos==len(data)
qq=list(map(int,sys.argv[1:]));assert qq and len(qq)==len(set(qq)) and all(0<=q<29 for q in qq);out=Path('work/6002_annihilator_q'+'_'.join(map(str,qq))+'.bin')
with out.open('wb')as f:
 f.write(struct.pack('<IIII',magic,n,nr,len(qq)));f.write(struct.pack('<'+'I'*(n+len(qq)),*(keys[:n]+[keys[n+q]for q in qq])));f.write(minor)
 for col in cols[:n]+[cols[n+q]for q in qq]:f.write(col)
print(out,out.stat().st_size)
