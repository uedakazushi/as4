from pathlib import Path
import json,hashlib,subprocess,datetime
sha=lambda p:hashlib.file_digest(p.open('rb'),'sha256').hexdigest()
records=[]
for filename,parent,pivots,engine,proof in [('work/6600_original_nine_flat_B_unit_prefix_residual.bin','work/6594_original_nine_flat_B_source.bin','work/6600_original_nine_flat_B_unit_prefix_pivots.txt','work/6600_two_parameter_unit_prefix','work/6605_exact_replay_match.json'),('work/6693_global_B_nine_unit_prefix_residual.bin','work/6601_original_nine_flat_B_known_unit_prefix_residual.bin','work/6693_global_B_nine_unit_prefix_pivots.txt','work/6691_global_nine_known_AS_unit_prefix','work/6974_old_global_B_exact_SHA_replay_full_raw_sha.json')]:
 p=Path(filename);d=json.load(open(proof));expected=d['sha256']if 'sha256'in d else d['raw_sha256'];nb=d['bytes']if 'bytes'in d else d['raw_bytes'];assert p.stat().st_size==nb and sha(p)==expected
 assert not subprocess.check_output(['git','ls-files',str(p)])and subprocess.run(['git','check-ignore','-q',str(p)]).returncode==0
 for root in ['research_inputs','code']:
  q=subprocess.run(['rg','-l','-F',p.name,root],capture_output=True,text=True);assert q.returncode==1
 assert Path(parent).exists()and Path(pivots).exists()and Path(engine).exists();records.append(dict(path=str(p),bytes=nb,sha256=expected,retained_parent=parent,retained_parent_sha256=sha(Path(parent)),literal_pivots=pivots,literal_pivots_sha256=sha(Path(pivots)),full_raw_exact_replay_proof=proof,regenerate_argv=[engine,parent,'work/'+p.name.split('_residual.bin')[0]+'_restored','240',pivots],reason='Parked superseded conditional-B exploratory branch. Entire original raw byte SHA verified by prescribed exact replay (6605historicalfullbyteequality,6974freshSHAwithoutlargeoutput). Parents and all literal pivots/sourcecode preserved. No frozen code/input reference.'))
out=dict(status='CHECKED_TWO_FULL_RAW_SHA_REPLAY_VERIFIED_PARKED_B_CACHES_REMOVED',time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),records=records,total_bytes=sum(r['bytes']for r in records),retained_current='work/6954_after_failed_export_retry_factorized.bin.gz',retained_current_parent='work/6919_actual_unknown_divisor_pivot_factorized.bin.gz',frozen_formal_witnesses_unchanged=True)
Path('work/6976_removed_two_verified_parked_B_caches.json').write_text(json.dumps(out,indent=2)+'\n')
for r in records:Path(r['path']).unlink()
print(out['status'],out['total_bytes'])
