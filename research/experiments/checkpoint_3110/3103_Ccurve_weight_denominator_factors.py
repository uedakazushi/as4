from pathlib import Path
import gzip,pickle,json,time
from flint import fmpz_poly
start=time.monotonic();results=[]
with gzip.open('work/3100_Ccurve_fraction_free_weights.binary.gz','rb')as st:
 meta=pickle.load(st)
 for j in range(6):
  column=pickle.load(st);records=[]
  for i,(aa,bb)in enumerate(column):
   den=fmpz_poly(bb);powers=[]
   for F in [fmpz_poly([0,1]),fmpz_poly([-1,2]),fmpz_poly([1,1]),fmpz_poly([-2,1])]:
    k=0
    while den.degree()>0:
     q,r=divmod(den,F)
     if r:break
     den=q;k+=1
    powers.append(k)
   rec={'source':i,'unit_powers_xi_twoxi_minus1_xiplus1_ximinus2':powers,'remaining_degree':den.degree()}
   if den.degree()>0:rec['remaining_polynomial_coefficients']=[str(c)for c in den.coeffs()]
   records.append(rec)
  result={'target':j,'all_denominators_only_known_units':all(r['remaining_degree']==0 for r in records),'denominators':records};results.append(result);print('TARGET_KNOWN_UNIT_DENOMINATORS',j,result['all_denominators_only_known_units'],max(r['remaining_degree']for r in records),flush=True)
 assert pickle.load(st)['exact_fraction_free_solve']
Path('work/3103_Ccurve_weight_denominator_factors.json').write_text(json.dumps({'status':'EXACT_DENOMINATOR_FACTOR_CHECK','results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
