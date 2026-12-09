from pathlib import Path
import sys,json,time
sys.path.insert(0,'code');from discriminant_curve_sources import fresh_discriminant_sources
from univariate_rational_groebner import RationalUnivariateGroebner
from flint import fmpq_mpoly
st=time.monotonic();d=fresh_discriminant_sources(Path('.'));old=json.load(open('work/4508_discriminant_mu3_sources.json'));A=RationalUnivariateGroebner(tuple('w'+str(j)for j in range(9)))
for name,actual,prior in [('Q',d['Q'],old['Q']),('P',[d['P']],[old['P']]),('Pf',d['Pf'],old['Pf'])]:
 for j,(new,s)in enumerate(zip(actual,prior)):
  left=A.primitive(new);right=A.primitive(fmpq_mpoly(s,A.ctx))
  if left and right:
   lc=left.leading_coefficient();rc=right.leading_coefficient();assert left/lc==right/rc,(name,j)
  else:assert not left and not right
 print('FRESH_ORIGINAL_CURVE_SOURCE_FIELD_UNITS_MATCH',name,len(actual),time.monotonic()-st,flush=True)
Path('work/4528_fresh_discriminant_sources.json').write_text(json.dumps({'Q':list(map(str,d['Q'])),'P':str(d['P']),'Pf':list(map(str,d['Pf']))})+'\n');print('DONE',time.monotonic()-st,flush=True)
