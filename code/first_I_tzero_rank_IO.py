"""Integer source export and order-independent exact matrix binding."""
from pathlib import Path
import struct,hashlib,math

def export_integer_sources(cols,path):
 keys=sorted(k for k in cols if k<1665);assert len(keys)==344;records=[];terms=0
 with Path(path).open('wb') as f:
  f.write(struct.pack('<IIII',0x4153344B,0,344,0))
  for key in keys:
   dd={r:a.to_dict() for r,a in cols[key].items()};scale=math.lcm(*(int(c.denominator) for d in dd.values() for c in d.values()));records.append({'key':key,'integer_scale':str(scale)});f.write(struct.pack('<II',key,len(dd)))
   for row,d in sorted(dd.items()):
    f.write(struct.pack('<QI',row,len(d)))
    for ex,c in sorted(d.items()):
     assert len(ex)==2 and max(ex)<256;co=int(c.numerator)*(scale//int(c.denominator));a=str(co).encode();assert co;f.write(struct.pack('<II',int(ex[0])|(int(ex[1])<<8),len(a)));f.write(a);terms+=1
 assert terms==1348150
 return {'sources':344,'integer_terms':terms,'column_scales':records}

def matrix_digest(path):
 h=hashlib.sha256();h.update(b'AS4_TZERO_ZZ_SOURCE_CANONICAL_V1\n');terms=0;rowset=set();columns={}
 def exact(f,n):
  b=f.read(n)
  if len(b)!=n:raise ValueError('SHORT_INTEGER_MATRIX')
  return b
 def u32(f):return struct.unpack('<I',exact(f,4))[0]
 def u64(f):return struct.unpack('<Q',exact(f,8))[0]
 with Path(path).open('rb') as f:
  magic,unused,ns,nt=[u32(f) for j in range(4)];assert magic==0x4153344B and ns==344 and nt==0
  for j in range(ns):
   key,n=u32(f),u32(f);rr={}
   for i in range(n):
    row,nn=u64(f),u32(f);dd={}
    for k in range(nn):
     ex=u32(f);a=int(exact(f,u32(f)));assert a and not ex>>16 and ex not in dd;dd[ex]=a;terms+=1
    assert row not in rr;rr[row]=dd;rowset.add(row)
   assert key not in columns;columns[key]=rr
  assert not f.read(1)
 def add(n):h.update(str(n).encode()+b'\n')
 for key,rr in sorted(columns.items()):
  add(key);add(len(rr))
  for row,dd in sorted(rr.items()):
   add(row);add(len(dd))
   for ex,a in sorted(dd.items()):add(ex);add(a)
 return {'canonical_sha256':h.hexdigest(),'source_columns':ns,'all_rows':len(rowset),'integer_terms':terms}
