from pathlib import Path
import gzip,json,math,struct
from flint import fmpq
D=json.loads(gzip.decompress(Path('work/4562_diagonal_polynomial_residual.json.gz').read_bytes()));p=D['profiles'][1];ks=p['source_basis_keys']+D['target_keys'];rows=p['minor_row_keys'];rmap={r:i for i,r in enumerate(rows)};scales=[]
with open('work/4563_polynomial_square.bin','wb') as f:
 f.write(struct.pack('<IIII',0x4153344b,len(rows),len(rows),3))
 for key in ks:
  col={int(r):[fmpq(c)for c in cs]for r,cs in D['columns'][str(key)].items()};scale=math.lcm(*(int(c.denominator)for cs in col.values()for c in cs));scales.append(str(scale));sel=[(r,cs)for r,cs in col.items()if r in rmap];f.write(struct.pack('<II',key,len(sel)))
  for r,cs in sel:
   terms=[(e,int(c*scale))for e,c in enumerate(cs)if c];f.write(struct.pack('<QI',rmap[r],len(terms)))
   for e,c in terms:
    b=str(c).encode();f.write(struct.pack('<II',e,len(b)));f.write(b)
D['chosen_square_column_scales']=scales;D['chosen_square_profile_index']=1;Path('work/4563_literal_witness_metadata.json.gz').write_bytes(gzip.compress((json.dumps(D)+'\n').encode(),mtime=0));print('EXPORTED',len(rows),'basis',len(ks)-3)
