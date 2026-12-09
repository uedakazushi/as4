from pathlib import Path
import io,struct,json,math,time,sys,hashlib
from flint import fmpq,fmpq_poly
st=time.monotonic();inputpath=Path(sys.argv[1]if len(sys.argv)>1 else'work/4431_full_surjection_continue_state.bin');f=io.BytesIO(inputpath.read_bytes());r32=lambda:struct.unpack('<I',f.read(4))[0];r64=lambda:struct.unpack('<Q',f.read(8))[0];magic,_,ns,nt=[r32()for _ in range(4)];assert magic==0x4153344B and nt==0;groups={};empty=0;originalrows=set()
for j in range(ns):
 key,n=r32(),r32();col={}
 for _ in range(n):
  row,nn=r64(),r32();dd={};originalrows.add(row)
  for _ in range(nn):
   e,ln=r32(),r32();dd[e]=int(f.read(ln))
  col[row]=fmpq_poly([dd.get(e,0)for e in range(max(dd)+1)])
 if not col:empty+=1;continue
 h=next(iter(col.values()))
 for p in col.values():
  h=h.gcd(p)
  if h.degree()==0:break
 prim={}
 for row,p in col.items():
  prim[row],rr=divmod(p,h);assert not rr
 first=prim[min(prim)];lc=first.leading_coefficient();h*=lc;prim={row:p/lc for row,p in prim.items()}
 sig=tuple((int(row),tuple(str(c)for c in p.coeffs()))for row,p in sorted(prim.items()))
 if sig in groups:
  rec=groups[sig];rec['h']=rec['h'].gcd(h);rec['keys'].append(key)
 else:groups[sig]={'keys':[key],'h':h,'primitive':prim}
assert not f.read();out=Path('work/4435_proportional_compressed_state.bin');records=[]
with out.open('wb')as g:
 g.write(struct.pack('<IIII',magic,0,len(groups),0))
 for rec in groups.values():
  col={row:rec['h']*p for row,p in rec['primitive'].items()};lc=math.lcm(*(int(c.denominator)for p in col.values()for c in p.coeffs()));g.write(struct.pack('<II',rec['keys'][0],len(col)))
  for row,p in col.items():
   terms=[(e,int(c*lc))for e,c in enumerate(p.coeffs())if c];g.write(struct.pack('<QI',row,len(terms)))
   for e,c in terms:
    ss=str(c).encode();g.write(struct.pack('<II',e,len(ss)));g.write(ss)
  if len(rec['keys'])>1:records.append({'keys':rec['keys'],'gcd_scalar':[str(c)for c in rec['h'].coeffs()]})
report={'status':'EXACT_QQ_POLYNOMIAL_PROPORTIONAL_COLUMN_MODULE_COMPRESSION','input':str(inputpath),'input_sha256':hashlib.sha256(inputpath.read_bytes()).hexdigest(),'source_columns':ns,'empty_columns':empty,'compressed_columns':len(groups),'nontrivial_groups':records,'original_rows':len(originalrows),'output_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'output_bytes':out.stat().st_size,'seconds':time.monotonic()-st};Path('work/4435_proportional_compression_report.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items()if k!='nontrivial_groups'},'group_sizes',[len(r['keys'])for r in records],flush=True)
