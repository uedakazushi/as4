from pathlib import Path
import subprocess,json
assert json.load(open('work/7383_strict_projection_inverse_controls.json'))['status'].startswith('PASS_');assert len(json.load(open('work/7381_independent_unit_row_relations.json'))['drops'])==7
prefix=Path('work/7384_actual_seven_unit_row_projection');target=Path('/tmp/as4-research')/(prefix.name+'_factorized.bin.gz');link=Path(str(prefix)+'_factorized.bin.gz');tmp=Path(str(prefix)+'_factorized.bin.gz.incomplete');physicaltmp=Path(str(target)+'.incomplete');assert not target.exists()and not link.exists()and not physicaltmp.exists();tmp.symlink_to(physicaltmp);link.symlink_to(target)
with open(str(prefix)+'.txt','w')as f:subprocess.run(['work/7382_strict_unit_row_projection','work/7327_retry_actual_three_independent_unit_row_projection_factorized.bin.gz','work/7381_independent_literal_unit_row_relations.txt',str(prefix),'b308d4fd7f40914112ae74e1f693a8a1aebe1b749589340cca63dabf28a27dc2'],stdout=f,stderr=subprocess.STDOUT,check=True,timeout=1200)
# Native rename replaces the output symlink with the temporary symlink; its target is the physical temporary path.
assert link.is_symlink()and link.resolve()==physicaltmp;physicaltmp.rename(target);link.unlink();link.symlink_to(target)
print('ACTUAL_SEVEN_ROW_FORWARD_DONE_FULL_INVERSE_PENDING',flush=True)
