from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_generic_cover_irreducibility';parent='scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family';local='scalar_quarter_two_point_balanced_nondeg_form_I_generic_family_local_completeness'
files=['research_inputs/'+parent+'.json','research/proofs/'+parent.upper()+'.tex','research/proofs/'+local.upper()+'.tex']
D={'schema_version':1,'dependencies':[{'path':p,'sha256':hashlib.sha256(Path(p).read_bytes()).hexdigest()}for p in files],'specialization':{'hh':1,'t':0},'A':'y^5-3*y^4-18*y^3+78*y^2-107*y+89','B':'12*y^2-44*y+40','C':'5-3*y','discriminant':'4*(y-3)^2*(y+1)^3*(3*y-5)','second_squareclass_numerator':'7-y','second_squareclass_denominator':'3*y-5','q1_second_coefficient':'y^4-2*y^3-4*y^2+2*y+3','q2_scalar':'(y-3)*(y+1)','valuation_points':[-1,7],'expected_parities':[[1,0],[0,1]],'scope':'Geometric integrality of the constructed degree12 total space/component. Not geometric integrality of its degree12 geometric generic fiber, not exhaustion.'}
Path('research_inputs/'+slug+'.json').write_text(json.dumps(D,indent=2)+'\n')
