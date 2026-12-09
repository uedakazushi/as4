from pathlib import Path
import gzip,hashlib,json,subprocess,time
st=time.monotonic();duplicate=Path('work/4813_cached_replay_old_stage5_state.bin.gz');original=Path('work/4811_tzero_generic_source_rank_stage5_state.bin.gz');eq=Path('work/4814_cached_replay_equivalence.json');cert=json.loads(eq.read_text());assert cert['status'].startswith('PASS_CACHED_FACTOR_REPLAY') and original.is_file();fuser=subprocess.run(['fuser',str(duplicate)],capture_output=True,text=True);assert fuser.returncode==1,('DUPLICATE_STATE_IN_USE',fuser.stdout,fuser.stderr);h=hashlib.sha256();rawbytes=0
with gzip.open(duplicate,'rb') as f:
 while True:
  b=f.read(1024*1024)
  if not b:break
  h.update(b);rawbytes+=len(b)
assert rawbytes==cert['matrix_digest']['raw_bytes'];record={'action':'remove_only_exact_regenerable_duplicate_cached_replay_state','path':str(duplicate),'compressed_bytes':duplicate.stat().st_size,'compressed_sha256':hashlib.sha256(duplicate.read_bytes()).hexdigest(),'gzip_CRC_verified':True,'raw_bytes':rawbytes,'raw_sha256':h.hexdigest(),'retained_original_equivalent_complete_state':str(original),'all4577188_integer_terms_equivalence_certificate':str(eq),'equivalence_certificate_sha256':hashlib.sha256(eq.read_bytes()).hexdigest(),'canonical_matrix_sha256':cert['matrix_digest']['canonical_matrix_sha256'],'regeneration':'Read4805stage4 state with4813cachedengine optionalfixed2pivots; savedsource/operations/pivots/report unchanged','active_native_input_is_other_file':'4817_tzero_cached_source_rank_stage6_state.bin.gz','seconds':time.monotonic()-st};Path('work/4820_duplicate_state_cleanup_manifest.json').write_text(json.dumps(record,indent=2)+'\n');duplicate.unlink();print('REMOVED_ONLY_VERIFIED_DUPLICATE_STATE',record['compressed_bytes'],record['seconds'],flush=True)
