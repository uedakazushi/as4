from pathlib import Path
import json,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('qq','ss','uu'));seen={};factors={}
for path in sorted(Path('work/4602_boundary_zero_permuted').glob('run*_bad_polynomials.txt')):
 for line in path.read_text().splitlines():
  p=fmpq_mpoly(line,ctx);dd={}
  for ex,c in p.to_dict().items():assert ex[1:]==(0,0);dd[int(ex[0])]=c
  p=fmpq_poly([dd.get(j,fmpq(0))for j in range(max(dd)+1)]);p=p/p.leading_coefficient();key=tuple(map(str,p.coeffs()))
  if key in seen:continue
  co,fs=p.factor();check=fmpq_poly([co]);entries=[]
  for f,e in fs:
   check=check*f**e;f=f/f.leading_coefficient();fk=tuple(map(str,f.coeffs()));factors.setdefault(fk,{'coefficients':list(fk),'degree':int(f.degree())});entries.append({'coefficients':list(fk),'exponent':int(e)})
  assert check==p;seen[key]={'coefficients':list(key),'factorization':entries}
rows=sorted(factors.values(),key=lambda r:(r['degree'],r['coefficients']));r={'status':'EXACT_FULL_MONOMIAL_BOUNDARY_UNIT_DIVISION_SUPPORT','chart':'W8=0','polynomial_count':len(seen),'factor_count':len(rows),'D_degree':sum(r['degree']for r in rows),'polynomials':list(seen.values()),'factors':rows,'seconds':time.monotonic()-st};Path('work/4607_boundary_zero_permuted_bad_inventory.json').write_text(json.dumps(r,indent=2)+'\n');print({k:v for k,v in r.items()if k not in ['polynomials','factors']},flush=True)
