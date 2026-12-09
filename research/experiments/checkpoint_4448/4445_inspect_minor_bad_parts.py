from pathlib import Path
import json,math,time
from flint import fmpq,fmpq_poly
st=time.monotonic();q=fmpq_poly([0,1]);D=q*(q+1)*(q+25)*(9*q+1);recs=[];source=json.load(open('work/4437_minor_candidates.json'))
for case in [0,1]:
 p=Path('work/4442_minor_0_exact.json.proposal.json'if case==0 else'work/4443_minor_1_exact.json.proposal.json')
 if not p.exists():continue
 d=json.load(open(p));det=fmpq_poly([fmpq(c)for c in d['coefficients']]);stripped=det;allowed=fmpq_poly([1])
 while stripped.degree()>0:
  g=stripped.gcd(D)
  if g.degree()==0:break
  allowed*=g;stripped,rr=divmod(stripped,g);assert not rr
 scalar=fmpq_poly([1])
 for coeffs in source['minors'][case]['removed_scalar_polynomials']:scalar*=fmpq_poly([fmpq(c)for c in coeffs])
 whole=stripped*scalar
 while whole.degree()>0:
  g=whole.gcd(D)
  if g.degree()==0:break
  whole,rr=divmod(whole,g);assert not rr
 rec={'case':case,'determinant_degree':det.degree(),'determinant_bad_part_degree':stripped.degree(),'scalar_product_degree':scalar.degree(),'whole_bad_part_degree':whole.degree(),'whole_bad_part_coefficients':[str(c)for c in whole.coeffs()]};recs.append(rec);print({k:v for k,v in rec.items()if k!='whole_bad_part_coefficients'},time.monotonic()-st,flush=True)
 if case==0:gg=whole
 else:gg=gg.gcd(whole);print('QQ_MINOR_BAD_GCD_DEGREE',gg.degree(),flush=True)
Path('work/4445_minor_bad_parts.json').write_text(json.dumps(recs,indent=2)+'\n')
