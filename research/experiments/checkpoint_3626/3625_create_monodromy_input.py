from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_generic_four_sheet_monodromy';parent='scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family';integ='scalar_quarter_two_point_balanced_nondeg_form_I_generic_cover_irreducibility'
pencil=json.load(open('work/3621_conic_pencil_factorization.json'));C=next(p['polynomial']for p in pencil['factors']if p['degrees'][-1]==3);P=json.load(open('work/3622_pencil_absolute_rank_h2y0.json'))['polynomial'].replace('**','^')
files=['research_inputs/'+parent+'.json','research/proofs/'+integ.upper()+'.tex']
D={'schema_version':1,'dependencies':[{'path':p,'sha256':hashlib.sha256(Path(p).read_bytes()).hexdigest()}for p in files],'pencil_cubic':C,'determinant_prefactor':'hh^4*(t-2)*(t+2)*(hh+y)*(2*hh^3-hh^2*y+1)/32','specialization_h_y':[2,0],'specialized_cubic':P,'specialized_cubic_content':8,'discriminant_scalar':386201104,'discriminant_squarefree_part':'32*t^8-704*t^6-4247*t^4+42252*t^2+833','logarithmic_matrix_shape':[60,45],'logarithmic_matrix_rank':44,'scope':'Geometric monodromy S4 over K(h,y,t) only; not full12sheet group and not candidate exhaustion.'}
Path('research_inputs/'+slug+'.json').write_text(json.dumps(D,indent=2)+'\n')
