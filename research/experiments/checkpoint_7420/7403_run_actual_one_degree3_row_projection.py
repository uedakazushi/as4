from pathlib import Path
import subprocess,json,hashlib
positive=json.load(open('work/7396_actual_degree3_support14_relation_report.json'));assert positive['valid_relations']==1 and positive['relations'][0]['successful_integer_identities']==637 and positive['relations'][0]['drop_known_unit'];parent=json.load(open('work/7388_full_actual_seven_unit_projection_inverse_binding.json'));relation='work/7395_independent_degree3_anchor_check_literal_relations.txt';exe='work/7382_strict_unit_row_projection'
control='work/7383_zero_three_targets.bin';sha=hashlib.file_digest(open(control,'rb'),'sha256').hexdigest()
with open('work/7403_actual_literal_zero_target_control.txt','w')as f:subprocess.run([exe,control,relation,'work/7403_actual_literal_zero_target_control',sha],stdout=f,stderr=subprocess.STDOUT,check=True)
c=json.load(open('work/7403_actual_literal_zero_target_control_report.json'));assert c['actual_target_plus_one_rejections']==3 and c['all_actual_augmented_row_ZZ_identities']==4
prefix=Path('work/7403_actual_one_degree3_unit_row_projection');target=Path('/tmp/as4-research')/(prefix.name+'_factorized.bin.gz');link=Path(str(prefix)+'_factorized.bin.gz');tmp=Path(str(prefix)+'_factorized.bin.gz.incomplete');physicaltmp=Path(str(target)+'.incomplete');assert not target.exists()and not link.exists()and not physicaltmp.exists();tmp.symlink_to(physicaltmp);link.symlink_to(target)
with open(str(prefix)+'.txt','w')as f:subprocess.run([exe,parent['child'],relation,str(prefix),parent['child_raw_sha256']],stdout=f,stderr=subprocess.STDOUT,check=True,timeout=1000)
assert link.is_symlink()and link.resolve()==physicaltmp;physicaltmp.rename(target);link.unlink();link.symlink_to(target);print('ACTUAL_ONE_DEGREE3_ROW_FORWARD_DONE_FULL_INVERSE_PENDING',flush=True)
