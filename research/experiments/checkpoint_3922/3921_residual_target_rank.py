from pathlib import Path
import struct,json,time
from flint import nmod_mat
st=time.monotonic();f=Path('work/3917_GF_reduced_source_run_state.bin').open('rb')
def ui(n):
 b=f.read(n);assert len(b)==n;return int.from_bytes(b,'little')
assert ui(4)==0x4153344D;p=ui(4);ns=ui(4);nt=ui(4);sample=[2,3,7];powers=[[pow(z,j,p)for j in range(256)]for z in sample];cols=[]
for j in range(ns+nt):
 key=ui(4);n=ui(4);dd={}
 for k in range(n):
  row=ui(8);nn=ui(4)
  if j<ns:f.seek(8*nn,1);continue
  val=0
  for m,a in struct.iter_unpack('<II',f.read(8*nn)):val=(val+a*powers[0][m&255]*powers[1][(m>>8)&255]*powers[2][(m>>16)&255])%p
  if val:dd[row]=val
 if j>=ns:cols.append(dd)
rows=sorted({r for dd in cols for r in dd});rank=nmod_mat([[dd.get(r,0)for dd in cols]for r in rows],p).rank();report={'scope':'Discovery only; target rank at one parameter value','source_prefix_pivots':861,'sample':sample,'prime':p,'target_rank':rank,'remaining_target_monomials':len(rows),'seconds':time.monotonic()-st};Path('work/3921_residual_target_rank.json').write_text(json.dumps(report,indent=2)+'\n');print(report)
