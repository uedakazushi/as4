from pathlib import Path
import hashlib,json
slug='scalar_quarter_two_point_balanced_nondeg_form_II_constructed_fiber_geometry'
names=['canonical_moduli','simultaneous_surface_uniform_AS','y_line_complete']
deps=[]
for n in names:
 p=Path('certificates/scalar_quarter_two_point_balanced_nondeg_form_II_'+n+'_certificate.json');deps.append({'path':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'status':json.loads(p.read_text())['status']})
d={'scope':'Exact fiber geometry of the already proved constructed B family. No completeness assertion for original nonzero candidates at general xi.','dependencies':deps,'coordinate_map':{'xi':'alpha*beta*(alpha**2-1)/4','eta':'beta**2*(alpha**2-1)**3/64','t':'-beta*(alpha-1)**2*(alpha+1)/8'},'inverse_map':{'alpha':'xi/(xi+2*t)','beta':'-(xi+2*t)**3/(t*(xi+t))'},'quadric':'t**2+xi*t+eta','B_open':'t*(xi+t)*(xi+2*t)*(2*xi+3*t-1)*(t+1)','base_divisors':{'D':'xi**2-4*eta','L':'eta-xi+1','C':'9*eta-2*xi**2-xi+1'}}
Path('research_inputs/'+slug+'.json').write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
