from pathlib import Path
import struct,json,time
from flint import nmod_mat
st=time.monotonic();path=Path('work/3911_global_M4_parallel_next_state.bin');data=path.read_bytes();off=0
def ui(n):
 global off
 z=int.from_bytes(data[off:off+n],'little');off+=n;return z
magic=ui(4);p=ui(4);ns=ui(4);nt=ui(4);assert magic==0x4153344D and nt==3;sample=[2,3,7];columns=[];blocks=[];keys=[]
for j in range(ns+nt):
 start=off;key=ui(4);n=ui(4);dd={};cost=0
 for k in range(n):
  row=ui(8);nn=ui(4);co=0;cost+=nn
  for t in range(nn):
   m=ui(4);a=ui(4);co=(co+a*pow(sample[0],m&255,p)*pow(sample[1],(m>>8)&255,p)*pow(sample[2],(m>>16)&255,p))%p
  if co:dd[row]=co
 columns.append((dd,cost));blocks.append(data[start:off]);keys.append(key)
assert off==len(data);monkeys=sorted({r for dd,c in columns for r in dd});order=sorted(range(ns),key=lambda j:(columns[j][1],len(columns[j][0]),keys[j]));mat=nmod_mat([[columns[j][0].get(r,0)for j in order]for r in monkeys],p);red,rank=mat.rref();selected=[order[next(j for j in range(ns)if red[i,j])]for i in range(rank)];keep=sorted(selected);targetrank=nmod_mat([[columns[j][0].get(r,0)for j in keep+list(range(ns,ns+nt))]for r in monkeys],p).rank();assert rank==targetrank
Path('work/3915_reduced_GF_source_basis.bin').write_bytes(struct.pack('<IIII',magic,p,rank,nt)+b''.join(blocks[j]for j in keep+list(range(ns,ns+nt))));report={'scope':'Numeric sparse source basis selection ONLY; final QQ target membership must be verified','source_count_before':ns,'selected_source_count':rank,'monomial_rows':len(monkeys),'prime':p,'sample':sample,'selected_original_source_keys':[keys[j]for j in keep],'seconds':time.monotonic()-st};Path('work/3915_source_basis_selection.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
