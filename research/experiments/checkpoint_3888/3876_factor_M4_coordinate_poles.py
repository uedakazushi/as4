from pathlib import Path
import json,gzip,sys,time
sys.path.insert(0,'code')
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('q',));D=json.loads(gzip.decompress(Path('work/3869_generic_axis_M4_coordinates.json.gz').read_bytes()));den={c[1]for dd in D['coordinates'].values()for c in dd.values()};factors={}
for ss in den:
 p=fmpq_mpoly(ss,ctx);dd=p.to_dict();deg=max((m[0]for m in dd),default=0);a=fmpq_poly([dd.get((j,),0)for j in range(deg+1)]);unit,ff=a.factor()
 for f,m in ff:
  f=f/f[f.degree()];factors[str(f)]=[str(f[j])for j in range(f.degree()+1)]
report={'coordinate_denominator_count':len(den),'distinct_irreducible_factors':factors,'seconds':time.monotonic()-st};Path('work/3876_M4_coordinate_poles.json').write_text(json.dumps(report,indent=2)+'\n');print(report)
