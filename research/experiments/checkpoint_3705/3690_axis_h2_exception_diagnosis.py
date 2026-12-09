from pathlib import Path
import json,hashlib
from flint import fmpq
D=json.load(open('certificates/scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_finite_open_Koszul_filtration_certificate.json'))
def poly(q,h):return sum((fmpq(c)*h**e for e,c in q),fmpq(0))
def val(q,h):
 de=poly(q['den'],h)
 if not de:return 'POLE'
 return [str(poly(q['real'],h)/de),str(poly(q['imag'],h)/de)]
r={'status':'EXACT_H2_DIAGNOSIS_NOT_AS_CLASSIFICATION','h':2,'x':'-7/2','principal_Pf_norm':val(D['principal_Pf_norm'],2)}
poles=[]
for j,point in enumerate(D['points']):
 for k,c in enumerate(point):
  for a,row in enumerate(c):
   for b,q in enumerate(row):
    if val(q,2)=='POLE':poles.append([j,k,a,b])
r['point_coefficient_poles']=poles
# Each stored pivot norm is in F (dimension4); evaluating its four Gaussian coefficients detects poles but not global unit status.
r['pivot_coefficient_poles']=[[j,k]for j,c in enumerate(D['pivot_norms'])for k,q in enumerate(c)if val(q,2)=='POLE']
print(r,flush=True);Path('work/3690_axis_h2_exception_diagnosis.json').write_text(json.dumps(r,indent=2)+'\n')
p=Path('research/STATE.json');s=json.loads(p.read_text());s['last_checkpoint'].update(last_successful_push_at_utc='2026-11-01T17:13:03Z',remote_base='2f423e4243ee633e1f6c43d999bd24ea23a0faa5');s['migration_status']['remote_push']='success_main_2f423e42_verified_20261101T171303Z';p.write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
