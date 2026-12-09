from pathlib import Path
import subprocess,sys
sys.path.insert(0,'code')
from first_I_double_cubic_generic_necessity import flint_flags
exe='/tmp/as4-research/7751_standalone_integer'
subprocess.run(['g++','-O2','-std=c++17','code/first_I_double_cubic_kfive_integer_rows.cpp',*flint_flags(Path.cwd()),'-lz','-lcrypto','-o',exe],check=True)
source=Path('work/7745_B_tau_tau4_integer_independent_controls.py').read_text()
for endpoint in [2,4]:
 s=source.replace('D=t*(t-4)','D=t*(t-'+str(endpoint)+')').replace("e=[-1,0,-1,0,0,0]if N else[0]*6","e="+repr([-1,-1,0,0,0,0]if endpoint==2 else[-1,0,-1,0,0,0])+"if N else[0]*6")
 s=s.replace("exe='work/7745_original_B_tau_tau4_integer_verifier'",'exe='+repr(exe)).replace('args=[exe,matrix,witness,prefix,wsha]','args=[exe,matrix,witness,prefix,wsha,str('+str(endpoint)+')]')
 s=s.replace('7745_B_integer_control','7751_standalone_tau'+str(endpoint)+'_control').replace('work/7745_control_native.txt','work/7751_tau'+str(endpoint)+'_control_native.txt').replace('work/7745_B_tau_tau4_integer_control_certificate.json','work/7751_tau'+str(endpoint)+'_standalone_control_certificate.json')
 path=Path('work/7751_control_'+str(endpoint)+'.py');path.write_text(s);subprocess.run([sys.executable,path],check=True)
print('BOTH_NATIVE_TWO_FACTOR_MODES_SYMPY_AND_NEGATIVES_PASS')
