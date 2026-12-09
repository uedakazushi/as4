from pathlib import Path
import gzip,pickle,json,time
from flint import fmpz_poly
start=time.monotonic()
with gzip.open('work/3100_Ccurve_fraction_free_weights.binary.gz','rb')as st:
 pickle.load(st);columns=[pickle.load(st)for k in range(6)];assert pickle.load(st)['exact_fraction_free_solve']
Hs=[]
for col in columns:
 D=fmpz_poly([1])
 for aa,bb in col:b=fmpz_poly(bb);D=(D//D.gcd(b))*b
 for F in [fmpz_poly([0,1]),fmpz_poly([-1,2]),fmpz_poly([1,1]),fmpz_poly([-2,1])]:
  while D.degree()>0:
   q,r=divmod(D,F)
   if r:break
   D=q
 Hs.append(D//D.content())
H=fmpz_poly([1])
for q in Hs:H=(H//H.gcd(q))*q
content,factors=H.factor();records=[{'coefficients':[str(c)for c in f.coeffs()],'exponent':int(e),'degree':f.degree()}for f,e in factors];print('FIRST_C_NONUNIT_DENOMINATOR_FACTOR_DEGREES',[(r['degree'],r['exponent'])for r in records],time.monotonic()-start,flush=True);Path('work/3107_Ccurve_denominator_factorization.json').write_text(json.dumps({'status':'EXACT_FIRST_C_COVER_NONUNIT_FACTOR_DECOMPOSITION','total_degree':H.degree(),'factors':records,'seconds':time.monotonic()-start},indent=2)+'\n')
