from pathlib import Path
import subprocess,sys,hashlib,json
source=Path('work/7745_B_tau_tau4_integer_independent_controls.py').read_text()
for endpoint in[2,4]:
 s=source.replace('k-5','k+2').replace('k-4','k+3').replace('subs(k,5)','subs(k,-2)').replace("11,5,2,3,3","11,-2,2,3,3").replace('D=t*(t-4)','D=t*(t-'+str(endpoint)+')')
 s=s.replace('[(0,1),(-2,1),(-4,1),(36,-5),(-24,10),(24,26)]','[(0,1),(-2,1),(-4,1),(1,2),(18,3),(-18,-9)]')
 s=s.replace("e=[-1,0,-1,0,0,0]if N else[0]*6","e="+repr([-1,-1,0,0,0,0]if endpoint==2 else[-1,0,-1,0,0,0])+"if N else[0]*6")
 s=s.replace("exe='work/7745_original_B_tau_tau4_integer_verifier'","exe='work/7763_original_signed_kappa_integer_verifier'").replace('args=[exe,matrix,witness,prefix,wsha]','args=[exe,matrix,witness,prefix,wsha,str('+str(endpoint)+'),"-2"]')
 s=s.replace('7745_B_integer_control','7764_signed_tau'+str(endpoint)+'_control').replace('work/7745_control_native.txt','work/7764_tau'+str(endpoint)+'_control_native.txt').replace('work/7745_B_tau_tau4_integer_control_certificate.json','work/7764_tau'+str(endpoint)+'_signed_integer_control_certificate.json')
 p=Path('work/7764_control_'+str(endpoint)+'.py');p.write_text(s);subprocess.run([sys.executable,p],check=True)
 assert json.load(open('work/7764_tau'+str(endpoint)+'_signed_integer_control_certificate.json'))['specialization_kappa']==-2
# Exact regression against the frozen kappa5 PB bytes, in a separate location.
args=[sys.executable,'work/7763_build_signed_original_nine_B_source.py','work/6300_two_parameter_double_root_original_source.json','work/6319_three_L_residual_targets.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_kfive_all_closed_AS_exclusion.json','/tmp/as4-research/7764_K5_B_regression_AS4K.bin','work/7764_K5_B_regression','5']
with open('work/7764_K5_B_regression_run.txt','w')as f:subprocess.run(args,stdout=f,stderr=subprocess.STDOUT,check=True)
p=Path('/tmp/as4-research/7764_K5_B_regression_AS4K.bin');assert hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()=='d80e80030ab6e654a71682023eac35ad6f755faee6757e206d8a03461904c543';p.unlink()
Path('work/7764_signed_B_builder_regression_certificate.json').write_text(json.dumps({'status':'PASS_SIGNED_B_BUILDER_ALL_FROZEN_KAPPA5_AS4K_BYTES_IDENTICAL','raw_sha256':'d80e80030ab6e654a71682023eac35ad6f755faee6757e206d8a03461904c543','all_root_bytes':11393952,'kappa_minus2_integer_both_factor_modes_independent_Sympy_controls_pass':True},indent=2)+'\n');print('SIGNED_INTEGER_AND_FROZEN_K5_B_REGRESSION_PASS',flush=True)
