from pathlib import Path
import io,struct,hashlib,json,sys,time
st=time.monotonic()
def read(path):
 f=io.BytesIO(Path(path).read_bytes());r32=lambda:struct.unpack('<I',f.read(4))[0];r64=lambda:struct.unpack('<Q',f.read(8))[0];magic,_,ns,nt=[r32()for _ in range(4)];assert magic==0x4153344B and nt==0;cols={}
 for _ in range(ns):
  key,nr=r32(),r32();col={}
  for _ in range(nr):
   row,nn=r64(),r32();ts={}
   for _ in range(nn):
    e,ln=r32(),r32();ts[e]=f.read(ln).decode()
   col[row]=ts
  cols[key]=col
 assert not f.read();return cols
left=sys.argv[1]if len(sys.argv)>1 else'work/4424_full_surjection_D_state.bin';right=sys.argv[2]if len(sys.argv)>2 else'work/4451_recorded_initial_134_state.bin';a=read(left);b=read(right);assert a==b,('PREFIX_COLUMN_MISMATCH',[(k,k in b and a[k]==b[k])for k in a if k not in b or a[k]!=b[k]][:5]);h=hashlib.sha256()
for key,col in sorted(a.items()):
 h.update(str(key).encode()+b':')
 for row,ts in sorted(col.items()):
  h.update(str(row).encode()+b':')
  for e,c in sorted(ts.items()):h.update(str(e).encode()+b'='+c.encode()+b';')
report={'status':'PASS_FRESH_PREFIX_ALL_SOURCE_KEYS_ROWS_QQ_COEFFICIENTS_EQUAL','left':left,'right':right,'source_columns':len(a),'canonical_sha256':h.hexdigest(),'seconds':time.monotonic()-st};print(report,flush=True);Path('work/4453_prefix_comparison_'+str(len(a))+'.json').write_text(json.dumps(report,indent=2)+'\n')
