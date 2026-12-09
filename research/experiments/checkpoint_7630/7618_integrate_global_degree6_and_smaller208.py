from pathlib import Path
import subprocess,json
G=json.load(open('work/7608_global_degree6_verification_binding.json'));assert G['status']=='PASS_ALL22_DEGREE6_GLOBAL_ACTUAL_ZZ_IDENTITIES'
for name in ['7610_certify_complete_old230_degree6_space','7612_materialize_actual_three_smaller208_targets','7613_adopt_exact_lazy208_small_coefficients','7617_update_degree6_global_and_small_coefficient_methods']:
 with open('work/'+name+'.txt','w')as f:subprocess.run(['.venv/bin/python','work/'+name+'.py'],stdout=f,stderr=subprocess.STDOUT,check=True)
 print('GLOBAL22_INTEGRATION_STEP',name,flush=True)
