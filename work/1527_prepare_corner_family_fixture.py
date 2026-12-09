from pathlib import Path
import json
r=json.loads(Path('work/1525_lambda3_corner_all_parameter_filtration_inputs.json').read_text());r['scope']='Allallowedcornerparametersu(4u²+1)!=0,ramifiedTcoverallowed';r['L']='8*u**2-2';r['family_coordinates']={str(sign):json.loads(Path('work/1495_lambda3_onezero_F0_corner_'+str(sign)+'_hilbert_report.json').read_text())['values']for sign in(1,-1)};Path('research_inputs/scalar_quarter_finite_three_simple_lambda3_onezero_corner_family.json').write_text(json.dumps(r,indent=2)+'\n')
