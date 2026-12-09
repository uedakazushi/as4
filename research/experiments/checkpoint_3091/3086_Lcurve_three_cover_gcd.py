from pathlib import Path
import gzip,pickle,json
from flint import fmpz_poly
paths=['work/3075_Lcurve_fraction_free_weights.binary.gz','work/3079_Lcurve_fraction_free_weights.binary.gz','work/3085_Lcurve_fraction_free_weights.binary.gz'];covers=[]
for path in paths:
 ds=[]
 with gzip.open(path,'rb')as st:
  pickle.load(st)
  for k in range(6):
   D=fmpz_poly([1])
   for aa,bb in pickle.load(st):b=fmpz_poly(bb);D=(D//D.gcd(b))*b
   ds.append(D)
  assert pickle.load(st)['exact_fraction_free_solve']
 covers.append(ds)
results=[]
for k in range(6):
 G=covers[0][k].gcd(covers[1][k]).gcd(covers[2][k]);powers=[]
 for F in [fmpz_poly([0,1]),fmpz_poly([-1,1]),fmpz_poly([-2,1])]:
  i=0
  while G.degree()>0:
   q,r=divmod(G,F)
   if r:break
   G=q;i+=1
  powers.append(i)
 rec={'target':k,'denominator_degrees':[d[k].degree()for d in covers],'common_xi_ximinus1_ximinus2_powers':powers,'nonunit_remainder_degree':G.degree()};results.append(rec);assert G.degree()==0;print(rec,flush=True)
Path('work/3086_Lcurve_three_cover_gcd.json').write_text(json.dumps({'status':'PASS_THREE_COVERS_LEAVE_ONLY_KNOWN_PARAMETER_UNITS','results':results},indent=2)+'\n')
