from pathlib import Path
import json,subprocess,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
lam=(2*k+1)/(2*k*t**3);cases=[];checks=0
for name,C1,C2 in [('nonzero',{16:k+t,256:k+3},{16:k*k-3*t,256:t+7}),('zero',{16:-(2*k+1)*(k+7),256:-2*(2*k+1)},{16:2*k*t**3*(k+7),256:4*k*t**3})]:
 base='/tmp/as4-research/8055_target_preview_'+name;cols={10:{16:1},6000:{16:k+7},6001:C1,6002:C2};parent=base+'_input.gz';ih=save(parent,matrix(cols,1))
 q=subprocess.run(['work/8054_native',parent,base,ih],capture_output=True,text=True);assert q.returncode==0,(q.stdout,q.stderr)
 R=json.load(open(base+'.json'));O=decode(base+'_target_only.bin.gz')[0];assert set(O)=={9000}
 for w in [16,256]:assert S.cancel(O[9000].get(w,0)-C1.get(w,0)-lam*C2.get(w,0))==0;checks+=1
 assert R['combined_target_zero']==(name=='zero')
 q=subprocess.run(['work/8054_native',parent,base+'_wrong_input_hash','0'*64],capture_output=True,text=True);assert q.returncode!=0
 cases.append(dict(case=name,all_actual_full_input_and_output_checked=True,zero_as_expected=R['combined_target_zero']))
Path('work/8055_anti_invariant_target_preview_independent_certificate.json').write_text(json.dumps(dict(status='PASS_ANTI_INVARIANT_TARGET_COMBINATION_PREVIEW_INDEPENDENT_SYMPY_BOTH_ZERO_AND_NONZERO_AND_FRESH_INPUT_HASH_REJECTION',cases=cases,all_sympy_target_word_identities=checks,mathematical_module_operation_applied=False,original_membership_claim=False),indent=2)+'\n')
print('ANTI_INVARIANT_TARGET_PREVIEW_INDEPENDENT_CONTROLS_PASS',checks)
