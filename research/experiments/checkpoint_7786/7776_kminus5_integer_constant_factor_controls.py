from pathlib import Path
import subprocess,sys,json
sys.path.insert(0,'code');from first_I_double_cubic_generic_necessity import flint_flags
s=Path('code/first_I_double_cubic_signed_integer_rows.cpp').read_text().replace('#include "first_I_kfive_integer_stream.hpp"','#include "../code/first_I_kfive_integer_stream.hpp"');marker='for(auto f:sf)if';assert marker in s;s=s.replace(marker,'for(auto&f:sf)if(!f[1]){if(!f[0])throw std::runtime_error("identically zero known factor");f={0,1};}'+marker);Path('work/7776_signed_integer_constant_factor_verifier.cpp').write_text(s)
with open('work/7776_integer_compile.txt','w')as f:subprocess.run(['g++','-O2','-std=c++17','work/7776_signed_integer_constant_factor_verifier.cpp',*flint_flags(Path.cwd()),'-lz','-lcrypto','-o','work/7776_signed_integer_constant_factor_verifier'],stdout=f,stderr=subprocess.STDOUT,check=True)
for endpoint in[2,4]:
 s=Path('work/7764_control_'+str(endpoint)+'.py').read_text().replace('k+2','k+5').replace('k+3','k+6').replace('subs(k,-2)','subs(k,-5)').replace('11,-2,2,3,3','11,-5,2,3,3').replace('[(0,1),(-2,1),(-4,1),(1,2),(18,3),(-18,-9)]','[(0,1),(-2,1),(-4,1),(16,5),(0,1),(-36,-24)]').replace('work/7763_original_signed_kappa_integer_verifier','work/7776_signed_integer_constant_factor_verifier').replace('",\"-2\"]','",\"-5\"]').replace(',"-2"]',',"-5"]').replace('7764','7776')
 p=Path('work/7776_control_'+str(endpoint)+'.py');p.write_text(s);subprocess.run([sys.executable,p],check=True);d=json.load(open('work/7776_tau'+str(endpoint)+'_signed_integer_control_certificate.json'));assert d['specialization_kappa']==-5
print('KMINUS5_CONSTANT_H_DUMMY_KNOWN_TAU_AND_BOTH_INTEGER_MODES_PASS',flush=True)
