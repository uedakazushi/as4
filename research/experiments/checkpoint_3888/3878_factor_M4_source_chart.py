from pathlib import Path
import json,time
from flint import fmpz_poly
st=time.monotonic();raw=set(Path('work/3868_generic_axis_M4_relations_generic_factors.txt').read_text().splitlines());fac={}
for n,ss in enumerate(raw):
 a=list(map(int,ss.split()));assert len(a)==a[0]+1;p=fmpz_poly(a[1:]);unit,ff=p.factor()
 for f,m in ff:
  cs=[int(f[j])for j in range(f.degree()+1)]
  if cs[-1]<0:cs=[-c for c in cs]
  fac[tuple(cs)]=True
 if n%100==0:print('FACTOR_CHART',n,len(raw),len(fac),time.monotonic()-st,flush=True)
report={'raw_distinct_logged_polynomials':len(raw),'irreducible_factors':[list(c)for c in sorted(fac,key=lambda c:(len(c),c))],'seconds':time.monotonic()-st};Path('work/3878_M4_source_chart_factors.json').write_text(json.dumps(report,indent=2)+'\n');print('FACTORED_M4_CHART',len(fac),time.monotonic()-st,flush=True)
