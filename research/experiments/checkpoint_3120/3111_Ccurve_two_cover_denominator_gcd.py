from pathlib import Path
import gzip,pickle,json,time
from flint import fmpz_poly
start=time.monotonic()
def read(path):
 out=[]
 with gzip.open(path,'rb')as st:
  pickle.load(st)
  for j in range(6):
   col=pickle.load(st);den=fmpz_poly([1])
   for aa,bb in col:
    b=fmpz_poly(bb);den=(den//den.gcd(b))*b
   out.append(den)
  assert pickle.load(st)['exact_fraction_free_solve']
 return out
x=read('work/3100_Ccurve_fraction_free_weights.binary.gz');y=read('work/3109_Ccurve_fraction_free_weights.binary.gz');results=[]
for j in range(6):
 h=x[j].gcd(y[j]);powers=[]
 for F in [fmpz_poly([0,1]),fmpz_poly([-1,2]),fmpz_poly([1,1]),fmpz_poly([-2,1])]:
  k=0
  while h.degree()>0:
   q,r=divmod(h,F)
   if r:break
   h=q;k+=1
  powers.append(k)
 primitive=h//h.content();rec={'target':j,'first_denominator_degree':x[j].degree(),'second_denominator_degree':y[j].degree(),'common_known_unit_powers':powers,'common_nonunit_degree':primitive.degree(),'common_nonunit_coefficients':[str(c)for c in primitive.coeffs()]};results.append(rec);print(rec,flush=True)
Path('work/3111_Ccurve_two_minor_denominator_gcd.json').write_text(json.dumps({'status':'EXACT_TWO_MINOR_DENOMINATOR_GCD','results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
