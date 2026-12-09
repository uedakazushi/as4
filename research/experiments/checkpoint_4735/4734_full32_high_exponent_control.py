from pathlib import Path
import struct,subprocess,gzip,json
from flint import fmpz_mpoly_ctx
ctx=fmpz_mpoly_ctx.get(('s','q','u'));s,q,u=ctx.gens();columns=[{10:ctx.constant(1),11:q**260+1},{10:s**300+u,11:u**512+s}];path='work/4734_full32_high_exponent.bin'
with Path(path).open('wb') as f:
 f.write(struct.pack('<IIII',0x41533458,0,2,0))
 for j,col in enumerate(columns):
  f.write(struct.pack('<II',j,len(col)))
  for row,pol in col.items():
   dd=pol.to_dict();f.write(struct.pack('<QI',row,len(dd)))
   for ex,c in dd.items():b=str(c).encode();f.write(struct.pack('<IIII',*map(int,ex),len(b)));f.write(b)
binary='work/4734_source_rank_weighted_unit_engine';pre='work/4734_full32_high_exponent_prepared';p=subprocess.run([binary,path,pre,'0'],capture_output=True);assert p.returncode==0,(p.stdout,p.stderr);r=json.load(open(pre+'_report.json'));assert r['state_saved'] and r['source_rows_normalized']==0 and r['source_column_normalizations']==0;raw=gzip.decompress(Path(pre+'_state.bin.gz').read_bytes());assert len(raw)==len(Path(path).read_bytes());
import io
stream=io.BytesIO(raw)
def read(fmt):return struct.unpack(fmt,stream.read(struct.calcsize(fmt)))
assert read('<IIII')==(0x41533458,0,2,0)
for j,col in enumerate(columns):
 key,count=read('<II');assert key==j and count==len(col);reconstructed={}
 for _ in range(count):
  row,terms=read('<QI');d={}
  for k in range(terms):
   a,b,c,length=read('<IIII');d[(a,b,c)]=int(stream.read(length))
  reconstructed[row]=ctx.from_dict(d)
 assert reconstructed==col
assert not stream.read(1)
p=subprocess.run([binary,'/dev/stdin',pre+'_resumed','10'],input=raw,capture_output=True);assert p.returncode==0,(p.stdout,p.stderr);r=json.load(open(pre+'_resumed_report.json'));assert r['status']=='ALL_SOURCE_COLUMNS_ZERO_EXACT_GENERIC_RANK' and r['new_exact_monomial_pivots']==2;report={'status':'PASS_FULL32_POLYNOMIAL_EXPONENTS_300_260_512_AND_COMPRESSED_RESTART_RANK2','exponents':[300,260,512],'source_rank':2,'all_seven_source_terms_roundtrip_equal':True};Path('work/4734_full32_high_exponent_control.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'])
