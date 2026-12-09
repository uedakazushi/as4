from pathlib import Path
import json,gzip,hashlib,subprocess
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);parent='work/7496_control_parent.bin.gz';raw=gzip.open(parent,'rb').read();sha=hashlib.sha256(raw).hexdigest();old=decode(parent);manifest='work/7531_control_target_manifest.txt';Path(manifest).write_text('2\n6000 2 4096 65536\n6001 2 4096 65536\n');out='work/7531_control_two_targets.bin.gz';report='work/7531_control_two_targets.json';args=['work/7530_strict_extract_selected_actual_target_cells',parent,manifest,out,sha,report]
def run(a,log,good=True):
 with open(log,'w')as f:r=subprocess.run(a,stdout=f,stderr=subprocess.STDOUT)
 assert(r.returncode==0)==good,(log,r.returncode)
run(args,'work/7531_control_target_restriction.txt');new=decode(out);assert set(new)=={6000,6001}and new[6001]=={}
for key in new:assert new[key]=={w:v for w,v in old[key].items()if w in {4096,65536}}
assert gzip.open(out,'rb').read()[:16]==struct.pack('<4I',0x41533456,15,0,2)
neg=[]
for count in [1,8]:
 p=f'work/7531_missing_parent{count}.bin.gz';Path(p).write_bytes(Path(parent).read_bytes()[:-count]);a=list(args);a[1]=p;a[3]=f'work/7531_reject_trailer{count}.bin.gz';a[5]=f'work/7531_reject_trailer{count}.json';run(a,f'work/7531_reject_trailer{count}.txt',False);assert not Path(a[5]).exists();neg.append(f'parent_missing_trailer{count}')
a=list(args);a[3]='work/7531_reject_wrong_SHA.bin.gz';a[4]='0'*64;a[5]='work/7531_reject_wrong_SHA.json';run(a,'work/7531_reject_wrong_SHA.txt',False);assert not Path(a[5]).exists();neg.append('wrong_parent_SHA')
p='work/7531_bad_source_role_manifest.txt';Path(p).write_text('1\n10 1 4096\n');a=list(args);a[2]=p;a[3]='work/7531_reject_source_role.bin.gz';a[5]='work/7531_reject_source_role.json';run(a,'work/7531_reject_source_role.txt',False);assert not Path(a[5]).exists();neg.append('source_role_requested_as_target_rejected')
Path('work/7531_target_row_restriction_controls.json').write_text(json.dumps(dict(status='PASS_TARGET_ROW_RESTRICTION_EXACT_LITERAL_CELLS_ROLES_ZERO_TARGET_KEY_AND_STRICT_PARENT_SHA_TRAILER_NEGATIVES',all_retained_literal_values_equal=True,zero_target_key_retained=True,negative_controls=neg),indent=2)+'\n');print('PASS_TARGET_RESTRICTION_CONTROLS')
