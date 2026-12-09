from pathlib import Path
import json,time,hashlib
from flint import fmpq,fmpq_poly
st=time.monotonic();r=json.load(open('certificates/scalar_quarter_two_point_balanced_nondeg_form_I_triple_cubic_finite_open_exclusion_certificate.json'));E=fmpq_poly([fmpq(c)for c in r['exception_polynomial_coefficients']]);a,fs=E.factor();back=fmpq_poly([a]);rows=[]
for q,e in fs:
 back*=q**e;q/=q.leading_coefficient();cs=list(map(str,q.coeffs()));key=hashlib.sha256('|'.join(cs).encode()).hexdigest()[:20];rows.append({'key':key,'degree':q.degree(),'multiplicity':int(e),'coefficients':cs});print('EXCEPTION_FACTOR',key,'degree',q.degree(),'q',str(q)if q.degree()<=7 else'large',time.monotonic()-st,flush=True)
assert back==E and all(e==1 for q,e in fs);Path('work/5644_triple_curve_exception_factors.json').write_text(json.dumps({'status':'EXACT_DEGREE75_EXCEPTION_FACTOR_INVENTORY_NOT_CLOSED_CLASSIFICATION','factors':rows,'degree':E.degree(),'seconds':time.monotonic()-st},indent=2)+'\n');print('ALL_EXCEPTION_FACTORS_RECONSTRUCT',len(rows),time.monotonic()-st,flush=True)
