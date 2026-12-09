"""Canonical exact digest of selected integer columns, independent of row order."""
import struct,hashlib
from pathlib import Path

def matrix_digest(path):
 def exact(f,n):
  b=f.read(n)
  if len(b)!=n:raise ValueError('truncated matrix')
  return b
 def u32(f):return struct.unpack('<I',exact(f,4))[0]
 def u64(f):return struct.unpack('<Q',exact(f,8))[0]
 h=hashlib.sha256();term_count=0
 def add_int(n):h.update(str(n).encode()+b'\n')
 with Path(path).open('rb') as f:
  magic,n,nr,nt=[u32(f) for _ in range(4)];assert magic==0x41533447
  for q in [magic,n,nr,nt]:add_int(q)
  keys=[u32(f) for _ in range(n+nt)];minor=[u64(f) for _ in range(n)];assert len(set(keys))==len(keys) and len(set(minor))==len(minor)
  for q in keys+minor:add_int(q)
  rowset=set()
  for key in keys:
   rows={}
   for k in range(u32(f)):
    row=u64(f);assert row not in rows;terms={}
    for j in range(u32(f)):
     mon=u32(f);co=int(exact(f,u32(f)));assert mon not in terms and co and not mon>>24;terms[mon]=co;term_count+=1
    rows[row]=terms;rowset.add(row)
   add_int(key);add_int(len(rows))
   for row,terms in sorted(rows.items()):
    add_int(row);add_int(len(terms))
    for mon,co in sorted(terms.items()):add_int(mon);add_int(co)
  assert len(rowset)==nr and set(minor)<=rowset and not f.read(1)
 return {'canonical_sha256':h.hexdigest(),'sources':n,'targets':nt,'all_rows':nr,'target_keys':keys[n:],'integer_terms':term_count}

if __name__=='__main__':
 import sys,json
 print(json.dumps(matrix_digest(sys.argv[1])))
