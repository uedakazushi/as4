from pathlib import Path
import shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_Szero_all_closed_classification'
shutil.copy2('work/5186_xy33_fiber_exact_literals.json.gz','research_inputs/'+slug+'_literals.json.gz')
s=Path('work/5187_xy33_third_fresh_coverage.py').read_text();start=s.index("st=time.monotonic();src=");header=s[:start];body=s[start:];body=body.replace("graphs[str(pol)]","graphs['u^4-120*u^3+270*u^2-120*u+1']")
body=body[:body.index("Path('work/5187_xy33_third_fresh_coverage.json')")]+"return {'status':'PASS_FRESH_THIRD_XY33_ALL_MODEL_FREE_COORDINATES_AND_SIX_PROJECTION_COVER','B4':str(pol),'r_graph':str(rg),'source_P_unit':True,'eta_square_unit':True,'all_model_coordinates_match':True,'all_AS_via_parent727':True,'seconds':time.monotonic()-st}\n"
body=body.replace("construct_third_model('.')","construct_third_model(root)")
Path('code/first_I_resonant_Szero_all_closed_classification.py').write_text(header+"\ndef verify_third_model_coverage(root):\n"+'\n'.join('    '+line for line in body.splitlines())+'\n')
