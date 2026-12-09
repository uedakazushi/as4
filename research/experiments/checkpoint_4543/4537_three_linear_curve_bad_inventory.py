from pathlib import Path
import json
from flint import fmpq,fmpq_poly
D=json.load(open('work/4495_discriminant_restricted_necessity.json'));records=[]
for r in D['records']:
 p=fmpq_poly(list(map(fmpq,r['reciprocal_gcd_coefficients'])));co,fs=p.factor();rec={'target':r['target_key'],'degree':p.degree(),'factors':[{'degree':f.degree(),'coefficients':[str(c)for c in f.coeffs()],'power':e}for f,e in fs]};records.append(rec)
 print(rec,flush=True)
Path('work/4537_three_linear_curve_bad_inventory.json').write_text(json.dumps({'status':'INVENTORY_ONLY_NOT_NECESSITY_PROOF','records':records},indent=2)+'\n')
