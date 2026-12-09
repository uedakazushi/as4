from pathlib import Path
import json,hashlib,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_all_closed_linear_necessity'
old=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_generic_linear_boundary_reduction.json'))
keys=['family_input','quadric_input','split_verifier','curve_source_helper','necessity_proof','matrix_export_helper','linear_coefficients']
d={k:old[k] for k in keys};d.update({k+'_sha256':old[k+'_sha256'] for k in keys});d.update(scope='All closed t=0,xy=1,q=x^3 nonzero: two additional homogeneous linear conditions necessary on the original P-unit rank-six candidate scheme; no nonconstant parameter denominators except powers of q.',expected_full_binary_sha256=old['expected_full_binary_sha256'])
p=Path('research_inputs')/(slug+'_literal.json.gz');shutil.copy2('work/4395_allclosed_linear_literal.json.gz',p);d['literal']=str(p);keys.append('literal');d['literal_sha256']=hashlib.sha256(p.read_bytes()).hexdigest();d['pinned_paths']=keys
Path('research_inputs',slug+'.json').write_text(json.dumps(d,indent=2)+'\n')
