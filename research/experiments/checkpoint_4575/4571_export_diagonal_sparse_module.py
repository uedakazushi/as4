from pathlib import Path
import json,gzip,math,struct
from flint import fmpq
D=json.loads(gzip.decompress(Path('work/4563_literal_witness_metadata.json.gz').read_bytes()));ks=D['source_keys']+D['target_keys']
with open('work/4571_diagonal_sparse_module.bin','wb')as f:
 f.write(struct.pack('<IIII',0x4153344b,0,len(D['source_keys']),3))
 for key in ks:
  col={int(r):[fmpq(c)for c in cs]for r,cs in D['columns'][str(key)].items()};den=math.lcm(*(int(c.denominator)for cs in col.values()for c in cs));content=math.gcd(*(int(c*den)for cs in col.values()for c in cs))or 1;scale=fmpq(den,content);f.write(struct.pack('<II',key,len(col)))
  for r,cs in col.items():
   ts=[(e,int(c*scale))for e,c in enumerate(cs)if c];f.write(struct.pack('<QI',r,len(ts)))
   for e,c in ts:
    b=str(c).encode();f.write(struct.pack('<II',e,len(b)));f.write(b)
print('EXPORTED_FULL_SPARSE_DIAGONAL_MODULE',len(D['source_keys']),len(D['row_keys']))
