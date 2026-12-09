from pathlib import Path
import struct,json,time
from flint import nmod_mat
st=time.monotonic();f=Path('work/3900_combined_GF_state.bin').open('rb')
def ui(n):
 b=f.read(n);assert len(b)==n;return int.from_bytes(b,'little')
assert ui(4)==0x4153344D;p=ui(4);ns=ui(4);nt=ui(4);assert nt==12;targets=[{}for _ in range(nt)];source_entries=0
for i in range(ns+nt):
 key=ui(4);n=ui(4);dd={}
 for j in range(n):
  row=ui(8);nn=ui(4);assert nn==1;exp=ui(4);co=ui(4);assert exp==0;dd[row]=co
 if i<ns:source_entries+=n
 else:assert 6660<=key<6672;targets[key-6660]=dd
assert not f.read(1)and source_entries==0
rows=sorted({r for dd in targets for r in dd});M=nmod_mat([[dd.get(r,0)for dd in targets]for r in rows],p);K,n=M.nullspace();basis=[[int(K[j,i])for j in range(12)]for i in range(n)];small=nmod_mat([[sum(row[4*j+k]*z for k,z in enumerate([1,2,3,7]))%p for j in range(3)]for row in basis],p)if n else None;rank=small.rank()if small is not None else 0
report={'scope':'Bounded degree1 finite-field discovery ONLY, no global nonmembership conclusion','prime':p,'source_rank':6651,'target_count':12,'target_remainder_monomials':len(rows),'target_relation_nullity':n,'relation_rows':basis,'coefficient_matrix_rank_at237':rank,'seconds':time.monotonic()-st};Path('work/3902_combined_target_kernel.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
