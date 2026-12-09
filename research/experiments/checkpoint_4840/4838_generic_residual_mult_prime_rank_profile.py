from pathlib import Path
import struct,json,time
from flint import nmod_mat
st=time.monotonic();points=[(1117,2,3),(1117,3,5),(1117,5,7),(1000000007,2,3),(1000000007,3,5),(1000000007,5,7)];power=[[[pow(a,k,p) for k in range(256)],[pow(b,k,p) for k in range(256)]] for p,a,b in points];f=Path('work/4789_tzero_full_residual_ZZ.bin').open('rb');r32=lambda:struct.unpack('<I',f.read(4))[0];assert [r32() for k in range(4)]==[0x4153344B,0,344,0];columns=[];rows=set()
for j in range(344):
 key,n=r32(),r32();d=[{} for k in range(6)]
 for i in range(n):
  row,nn=struct.unpack('<QI',f.read(12));rows.add(row);v=[0]*6
  for k in range(nn):
   ex,ln=r32(),r32();co=int(f.read(ln));a,b=ex&255,(ex>>8)&255
   for u,(p,xx,yy) in enumerate(points):v[u]=(v[u]+(co%p)*power[u][0][a]*power[u][1][b])%p
  for u in range(6):d[u][row]=v[u]
 columns.append(d)
assert not f.read();rows=sorted(rows);records=[]
for u,(p,x,y) in enumerate(points):rank=int(nmod_mat([[c[u].get(row,0) for c in columns] for row in rows],p).rank());records.append({'prime':p,'point':[x,y],'GF_rank_lower_only':rank});print('GENERIC_SOURCE_GF_RANK_NOT_QQ_UPPER',p,x,y,rank,time.monotonic()-st,flush=True)
Path('work/4838_generic_residual_mult_prime_rank_profile.json').write_text(json.dumps({'status':'GF_ONLY_MULTIPRIME_GENERIC_SOURCE_LOWER_RANK_CHECK','records':records,'seconds':time.monotonic()-st},indent=2)+'\n')
