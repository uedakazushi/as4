from pathlib import Path
import hashlib,json,subprocess,datetime
r=json.load(open('work/6926_divisor_inverse_all_bytes_binding.json'));p=Path(r['original']);assert p.name=='6912_current309_exact_pair_reduction_factorized.bin.gz'
assert not subprocess.check_output(['git','ls-files',str(p)])and subprocess.run(['git','check-ignore','-q',str(p)]).returncode==0
for root in ['research_inputs','code']:
 q=subprocess.run(['rg','-l','-F',p.name,root],capture_output=True,text=True);assert q.returncode==1
h=hashlib.file_digest(p.open('rb'),'sha256').hexdigest();assert h==r['original_compressed_sha256']
new=Path(r['input']);assert hashlib.file_digest(new.open('rb'),'sha256').hexdigest()==r['input_compressed_sha256']
out=dict(status='CHECKED_REGENERABLE_PARENT_CACHE_REMOVED_AFTER_FULL_ORIGINAL_RAW_BYTE_SHA_RECONSTRUCTION_FROM_RETAINED_CHILD',time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),path=str(p),bytes=p.stat().st_size,sha256=h,original_uncompressed_sha256=r['original_uncompressed_sha256'],original_uncompressed_bytes=r['original_uncompressed_bytes'],retained_child=str(new),retained_literal_trace=r['literal_trace'],retained_inverse_manifest='work/6924_divisor_inverse_literal_manifest.txt',all_original_values_reconstruction_SHA_verified=True,regeneration='Use6923inverse source to serialize reconstructed columns instead of SHA-only output; same w32/w64/write_n and order. Full original raw SHA c091a5982091b1d93db654d234c4fb1412344f08c01da76368633128cd673e15 already verified. No unknown inverse needed. 6902canalso be reconstructed by reinsertingfourrowrelations from6912.',frozen_formal_witnesses_unchanged=True)
Path('work/6932_removed_reconstructed_parent_cache.json').write_text(json.dumps(out,indent=2)+'\n');p.unlink();print(out['status'],out['bytes'])
