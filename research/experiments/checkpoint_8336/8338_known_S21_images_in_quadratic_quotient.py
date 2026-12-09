"""Small diagnostic: remove only the six nonconstant known S21 images in K[tau]."""
from pathlib import Path
exec(Path('work/8313_quadratic_carrier_number_field_units.py').read_text().split('candidates=[]')[0])
word=17592186175744;fresh=json.load(open('work/8330_current_quadratic_row_numerators.json'));by={r['source']:r for r in fresh['records']if r['word']==word};images=[fieldpoly(m.terms(sf))for sf in m.SF];results=[]
for key in [1419,216,1376,1496,1651]:
 F=fieldpoly(by[key]['N']);rest=F;exps=[0]*21
 for j,image in enumerate(images):
  assert not image.is_zero
  if image.degree()<=0:continue
  while rest.degree()>=image.degree():
   Q,R=rest.div(image)
   if not R.is_zero:break
   rest=Q;exps[j]+=1
 results.append(dict(source=key,degree_before=F.degree(),degree_after_known_S21_image_divisions=rest.degree(),known_S21_powers=exps,residual_coefficients_primitive_K_pending=True));print('QUADRATIC_KNOWN_UNIT_IMAGES',key,F.degree(),rest.degree(),exps,flush=True)
Path('work/8338_quadratic_known_unit_image_diagnostic.json').write_text(json.dumps(dict(status='EXACT_KNOWN_S21_IMAGE_DIVISION_DIAGNOSTIC_GLOBAL_R_LIFT_PENDING',input_raw_sha256=fresh['input_raw_sha256'],word=word,results=results,unknown_parameter_exclusions_added=False,matrix_operation_applied=False),indent=2)+'\n')
