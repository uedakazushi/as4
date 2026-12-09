from pathlib import Path
import json,gzip,struct,io,time
from flint import nmod_mat
st=time.monotonic();inp=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_generic_complete.json'));f=io.BytesIO(gzip.decompress(Path(inp['source_export']).read_bytes()));r32=lambda:struct.unpack('<I',f.read(4))[0];magic,unused,ns,nt=[r32()for _ in range(4)];assert magic==0x41533451 and ns==826 and nt==3;keys=[];cols=[];rows=set()
for j in range(ns+nt):
 key,n=struct.unpack('<II',f.read(8));col={};keys.append(key)
 for k in range(n):
  row,nn=struct.unpack('<QI',f.read(12));terms=[];rows.add(row)
  for a in range(nn):
   ex,num,den=struct.unpack('<IqQ',f.read(20));terms.append((ex&255,(ex>>8)&255,num,den))
  col[row]=terms
 cols.append(col)
assert not f.read();rows=sorted(rows);reports=[]
for p,x in [(1009,2),(1009,3),(1009,5),(1013,2)]:
 y=pow(x,-1,p);values=[]
 for col in cols:values.append({row:sum(a*pow(b,-1,p)*pow(x,e,p)*pow(y,h,p)for e,h,a,b in ts)%p for row,ts in col.items()})
 M=nmod_mat([[v.get(row,0)for v in values[:ns]]for row in rows],p);rank=M.rank();aug=nmod_mat([[v.get(row,0)for v in values]for row in rows],p);arank=aug.rank()
 r={'prime':p,'x':x,'y':y,'source_rank':rank,'augmented_rank':arank,'source_columns':ns,'all_rows':len(rows)};reports.append(r);print('GF_TZERO_XY_ONE',r,time.monotonic()-st,flush=True)
Path('work/4191_tzero_xy_one_GF_probe.json').write_text(json.dumps({'status':'GF_PROPOSAL_ONLY_NO_QQ_PROOF','records':reports,'seconds':time.monotonic()-st},indent=2)+'\n')
