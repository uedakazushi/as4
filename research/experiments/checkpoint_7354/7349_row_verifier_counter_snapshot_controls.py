from pathlib import Path
import json,gzip,hashlib,subprocess
h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[:h.index('cols=')]);zero=' '.join(['0']*15);valid=f'2 16\n16 -2 1 {zero}\n256 1 1 {zero}\n';invalid=f'2 16\n16 -3 1 {zero}\n256 1 1 {zero}\n';records=[];base=[(10,{16:k+1,256:2*(k+1),4096:k*t+2}),(6000,{16:k*t+1,256:2*(k*t+1),4096:k+t})];exe='work/7345_stream_augmented_row_verifier_with_counters'
for name,cols,rels,wantvalid,counterrole in [('mixed',base,valid+invalid,1,'source'),('all_invalid',base,invalid,0,'source'),('target_counter',[(10,base[0][1]),(6000,{16:k*t+1,256:3*(k*t+1),4096:k+t})],valid,0,'target'),('zero_target',[(10,base[0][1]),(6000,{})],valid,1,None)]:
 prefix='work/7349_'+name;raw=encode(cols,1);Path(prefix+'_input.bin').write_bytes(raw);Path(prefix+'_relations.txt').write_text(str(2 if name=='mixed'else 1)+'\n'+rels)
 with open(prefix+'.txt','w')as log:subprocess.run([exe,prefix+'_input.bin',prefix+'_relations.txt',prefix,hashlib.sha256(raw).hexdigest()],stdout=log,stderr=subprocess.STDOUT,check=True)
 r=json.load(open(prefix+'_report.json'));assert r['valid_relations']==wantvalid and r['all_input_bytes_hashed_EOF_CRC_verified']
 if counterrole:
  snap=r['counterexample_snapshots'][0];assert snap['role']==counterrole;expected=encode([cols[0]],1)if counterrole=='source'else encode([cols[1]],0);assert gzip.open(snap['path'],'rb').read()==expected
 for q in r['relations']:
  if q['valid']:assert q['attempted_integer_identities']==q['successful_integer_identities']==2 and q['actual_target_plusone_negatives']==1
 if name=='all_invalid':assert r['parent_columns_parsed']==1 and r['unparsed_remainder_raw_drained_after_all_invalid']
 if name=='target_counter':assert r['parent_columns_parsed']==2 and not r['unparsed_remainder_raw_drained_after_all_invalid']
 records.append(dict(fixture=name,valid_relations=wantvalid,counter_role=counterrole,whole_snapshot_bytes_and_parent_SHA_checked=True))
prefix='work/7349_bad_parent_sha';raw=encode(base,1);Path(prefix+'_input.bin').write_bytes(raw)
with open(prefix+'.txt','w')as log:p=subprocess.run([exe,prefix+'_input.bin','work/7349_mixed_relations.txt',prefix,'0'*64],stdout=log,stderr=subprocess.STDOUT)
assert p.returncode!=0 and not Path(prefix+'_report.json').exists()
r=dict(status='PASS_EXACT_ROW_VERIFIER_FULL_SOURCE_AND_TARGET_COUNTER_SNAPSHOTS_MIXED_VALID_INVALID_EARLY_DRAIN_ZERO_TARGET_NEGATIVE_AND_WRONG_PARENT_SHA_REJECTION',controls=records,scope='Small independent byte fixtures and symbolic known-row identities; real data verification separate.');Path('work/7349_row_verifier_counter_snapshot_controls.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
