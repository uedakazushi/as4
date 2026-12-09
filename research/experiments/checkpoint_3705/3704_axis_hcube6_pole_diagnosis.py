from pathlib import Path
import json
from flint import fmpq_poly,fmpq
D=json.load(open('certificates/scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_finite_open_Koszul_filtration_certificate.json'));m=fmpq_poly([-6,0,0,1])
def pol(cc):
 dc={e:fmpq(v)for e,v in cc};return fmpq_poly([dc.get(j,0)for j in range(max(dc,default=0)+1)])
poles=[]
for j,pt in enumerate(D['points']):
 for k,c in enumerate(pt):
  for a,row in enumerate(c):
   for b,q in enumerate(row):
    if not(pol(q['den'])%m):poles.append([j,k,a,b])
r={'status':'EXACT_POLE_DIAGNOSIS_ONLY_NOT_AS','h_relation':'h³=6','x_relation':'6x³+125=0','point_coordinate_poles':poles,'principal_Pf_norm_numerator_zero':not(pol(D['principal_Pf_norm']['real'])%m),'principal_Pf_norm_denominator_zero':not(pol(D['principal_Pf_norm']['den'])%m)};Path('work/3704_axis_hcube6_pole_diagnosis.json').write_text(json.dumps(r,indent=2)+'\n');print(r,flush=True)
