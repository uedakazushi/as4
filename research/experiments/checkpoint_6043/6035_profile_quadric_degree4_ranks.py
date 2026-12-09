from pathlib import Path
import json,time,struct
from flint import nmod_mat
st=time.monotonic();data=Path('work/5894_double_surface_conditional_708_plus9.bin').read_bytes();pos=16;cols=[];rows=set()
for j in range(717):
 pos+=4;n=struct.unpack_from('<I',data,pos)[0];pos+=4;col={}
 for _ in range(n):
  row,nt=struct.unpack_from('<QI',data,pos);pos+=12;dd={}
  for _ in range(nt):e,ln=struct.unpack_from('<II',data,pos);pos+=8;dd[e]=int(data[pos:pos+ln]);pos+=ln
  if j<675:col[row]=dd;rows.add(row)
 if j<675:cols.append(col)
assert pos==len(data);rows=sorted(rows);prime=1009;records=[]
for k,t in[(8,9),(27,7),(2,7),(3,11),(5,13)]:
 powers={};vectors=[]
 for col in cols:
  v=[]
  for row in rows:
   value=0
   for e,c in col.get(row,{}).items():
    if e not in powers:powers[e]=pow(k,e&255,prime)*pow(t,(e>>8)&255,prime)%prime
    value=(value+c*powers[e])%prime
   v.append(value)
  vectors.append(v)
 rank=nmod_mat(vectors,prime).rank();records.append({'k':k,'tau':t,'rankQ4':rank});print(records[-1],flush=True)
Path('work/6035_quadric_degree4_rank_profiles.json').write_text(json.dumps({'status':'FINITE_PRIME_POINT_RANK_LOWER_BOUNDS_ONLY_NOT_GENERIC_UPPER','prime':prime,'records':records,'seconds':time.monotonic()-st},indent=2)+'\n')
