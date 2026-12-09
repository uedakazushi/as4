from pathlib import Path
import json,gzip,struct,io,time,math,hashlib
from fractions import Fraction
st=time.monotonic();inp=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_generic_complete.json'));source=Path(inp['source_export']);f=io.BytesIO(gzip.decompress(source.read_bytes()));r32=lambda:struct.unpack('<I',f.read(4))[0];magic,unused,ns,nt=[r32()for _ in range(4)];assert(magic,ns,nt)==(0x41533451,826,3);meta=[]
with Path('work/4192_xy_one_QQ_integer.bin').open('wb')as o:
 o.write(struct.pack('<IIII',0x4153345A,0,ns,nt))
 for j in range(ns+nt):
  key,n=struct.unpack('<II',f.read(8));col={}
  for k in range(n):
   row,nn=struct.unpack('<QI',f.read(12));dd={}
   for a in range(nn):
    ex,num,den=struct.unpack('<IqQ',f.read(20));e=(ex&255)-((ex>>8)&255);dd[e]=dd.get(e,Fraction(0))+Fraction(num,den)
   dd={e:c for e,c in dd.items()if c}
   if dd:col[row]=dd
  shift=min((e for dd in col.values()for e in dd),default=0);lcm=math.lcm(*(c.denominator for dd in col.values()for c in dd.values()))
  o.write(struct.pack('<II',key,len(col)))
  for row,dd in col.items():
   degree=max(dd)-shift;co=[int(dd.get(e+shift,0)*lcm)for e in range(degree+1)];assert all(abs(c)<2**63 for c in co);o.write(struct.pack('<QI',row,len(co)));o.write(struct.pack('<'+'q'*len(co),*co))
  meta.append({'source_key':key,'removed_x_Laurent_power':shift,'integer_multiplier':lcm})
assert not f.read();out={'status':'EXACT_QQ_XY_ONE_LAURENT_EXPORT_ONLY','curve':'t=0,y=x^-1,x nonzero','source_export':str(source),'source_export_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'source_columns':ns,'target_columns':nt,'column_scalings':meta,'seconds':time.monotonic()-st};Path('work/4192_xy_one_QQ_integer.json').write_text(json.dumps(out,indent=2)+'\n');print('EXACT_QQ_XY_ONE_INTEGER_EXPORT',ns,nt,time.monotonic()-st)
