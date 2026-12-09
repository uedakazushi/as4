from pathlib import Path
import struct,json,time
from flint import nmod_mat
st=time.monotonic();f=Path('work/3968_t_axis_M4_ZZ.bin').open('rb');rd=lambda:struct.unpack('<I',f.read(4))[0];magic,_,ns,nt=[rd()for _ in range(4)];assert magic==0x4153345A;cols=[];rows=set()
for j in range(ns+nt):
 key,n=rd(),rd();d={}
 for i in range(n):
  vk,nn=struct.unpack('<QI',f.read(12));cs=list(struct.unpack('<'+'q'*nn,f.read(8*nn)));d[vk]=cs;rows.add(vk)
 cols.append(d)
rows=sorted(rows);reports=[]
for tv in [11,13]:
 p=1009
 def ev(cs):
  z=0
  for c in reversed(cs):z=(z*tv+c)%p
  return z
 ds=[{key:ev(cs)for key,cs in d.items()}for d in cols];M=nmod_mat([[int(dd.get(k,0))for k in rows]for dd in ds[:ns]],p);rk=M.rank();ra=nmod_mat([[int(dd.get(k,0))for k in rows]for dd in ds],p).rank();reports.append({'t':tv,'rank_source':rk,'rank_with_three_targets':ra});print('T_AXIS_GF_SPAN_DISCOVERY',tv,rk,ra,time.monotonic()-st,flush=True)
Path('work/3970_t_axis_span.json').write_text(json.dumps({'scope':'GF discovery only, cannot prove generic membership or nonmembership','points':reports,'seconds':time.monotonic()-st},indent=2)+'\n')
