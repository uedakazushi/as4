from pathlib import Path
import gzip,json,sys,time
from flint import fmpq_poly,fmpq,fmpq_mpoly_ctx,fmpq_mpoly
meta=json.loads(gzip.decompress(Path('work/4563_literal_witness_metadata.json.gz').read_bytes()));F=fmpq_poly([fmpq(c)for c in meta['factor_60']['coefficients']]);ctx=fmpq_mpoly_ctx.get(('qq','ss','uu'));rows=[]
for name in sys.argv[1:]:
 for line in Path(name).read_text().splitlines():
  z=fmpq_mpoly(line,ctx);dd={}
  for ex,c in z.to_dict().items():assert ex[1:]==(0,0);dd[ex[0]]=c
  p=fmpq_poly([dd.get(j,fmpq(0))for j in range(max(dd)+1)]);h=p.gcd(F);assert h.degree()==0,('FACTOR60_NOT_PROTECTED',name,str(p));rows.append(int(p.degree()))
print('PASS_ALL_RECORDED_DIVISIONS_AND_PIVOTS_COPRIME_TO_OLD_DEGREE60_FACTOR',len(rows),'maxdeg',max(rows,default=0))
