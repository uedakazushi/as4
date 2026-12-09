from pathlib import Path
p=Path('work/3352_prepare_PML_parity_modules.py').read_text();p=p[:p.index("indices=raw['sources']")];p=p.replace('prime=998244353','prime=1004535809').replace('work/3352_PML_odd_M4','work/3355_PML_odd_M4');exec(compile(p,'true_QQ_source_reduction_second_FFTprime','exec'))
import subprocess,os
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
r=subprocess.run(['work/3351_pml_kernel_client','work/3355_PML_odd_M4.coo','work/3355_PML_odd_M4.out','-1'],env=env,capture_output=True,text=True,timeout=30);Path('work/3355_PML_odd_prime2.json').write_text(json.dumps({'returncode':r.returncode,'output':r.stdout,'stderr':r.stderr,'status':'SECOND_GF_KERNEL_IDENTITIES_ONLY'},indent=2,default=int)+'\n');print(r.stdout,flush=True)
