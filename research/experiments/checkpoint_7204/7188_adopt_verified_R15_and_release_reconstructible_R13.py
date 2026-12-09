from pathlib import Path
import json,hashlib,datetime,subprocess
r=json.load(open('work/7186_full_actual_R15_inverse_byte_binding.json'));assert r['status'].startswith('PASS_ENTIRE_ACTUAL_R15_EXTENSION');b=json.load(open('work/7184_actual_primary_R15_extension_binding.json'));old=Path(b['source']);new=Path(b['output']);assert hashlib.file_digest(new.open('rb'),'sha256').hexdigest()==b['output_compressed_sha256'];assert hashlib.file_digest(old.open('rb'),'sha256').hexdigest()==b['source_compressed_sha256'];assert old.stat().st_size==r['entire_compressed_byte_count']
# Match complete canonical input paths, never basename fragments.
pinned=[]
for p in Path('research_inputs').glob('*.json'):
 text=p.read_text()
 if str(old) in text:pinned.append(str(p))
assert not pinned,pinned
assert subprocess.run(['git','ls-files','--error-unmatch',str(old)],capture_output=True).returncode!=0
record=dict(status='VERIFIED_R15_ADOPTED_OLD_R13_CACHE_REMOVED_AFTER_FULL_ACTUAL_RAW_AND_COMPRESSED_BYTE_INVERSE',time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),primary=str(new),primary_sha256=b['output_compressed_sha256'],old_cache=str(old),old_compressed_sha256=b['source_compressed_sha256'],old_raw_sha256=b['source_uncompressed_sha256'],bytes_reclaimed=old.stat().st_size,inverse_all_actual_bytes_report='work/7186_full_actual_R15_inverse_byte_binding.json',regeneration='Run work/7182_inverse_r15_zero_step_to_r13 on7184 with outputoldpath andreport; entire actual old RAW and gzip compressed SHA+bytecount already reconstructed throughFIFO in7186. Onlyvalidforzero-stepR15candidate7184, notlaterGaussianchildren. Preserve7184untilreliableinverseoperatortraceexists.',formal_input_paths_containing_old_cache=pinned,gaussian_pivots=0,three_targets_still_nonzero=True,classification_complete=False)
old.unlink();Path('work/7188_verified_R15_adoption_cache_release.json').write_text(json.dumps(record,indent=2)+'\n');print(record['status'],record['bytes_reclaimed'])
