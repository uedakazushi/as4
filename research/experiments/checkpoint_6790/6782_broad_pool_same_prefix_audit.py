from pathlib import Path
import hashlib,json,time
start=time.monotonic();old='work/6768_global_L_relative_bounded_auto_completion';new='work/6781_broad_original_pool_global_L';a=Path(old+'_factorized.bin.gz');b=Path(new+'_factorized.bin.gz');assert a.stat().st_size==b.stat().st_size
with a.open('rb')as f,b.open('rb')as g:
 while True:
  x,y=f.read(1048576),g.read(1048576);assert x==y,'BROAD_SEARCH_PRODUCED_DIFFERENT_PREFIX'
  if not x:break
for i in range(6):assert Path(old+f'_auto_unitizer_{i}_weights.txt').read_bytes()==Path(new+f'_auto_unitizer_{i}_weights.txt').read_bytes()
assert Path(old+'_pivots.txt').read_bytes()==Path(new+'_pivots.txt').read_bytes()
x=json.load(open(old+'_report.json'));y=json.load(open(new+'_report.json'));assert x['final_target_statistics']==y['final_target_statistics']and x['target_unit_scales']==y['target_unit_scales']
r=dict(status='PASS_ALL_ACTUAL_COMPRESSED_BYTES_SIX_WITNESSES_AND_SEVEN_PIVOTS_IDENTICAL_BROAD_POOL_SEARCH_NO_IMPROVEMENT',retained=str(a),duplicate_removed=str(b),bytes=b.stat().st_size,sha256=hashlib.file_digest(a.open('rb'),'sha256').hexdigest(),all_actual_compressed_bytes_compared_directly=True,same_all_six_literal_source_combinations=True,same_all_seven_pivots=True,same_all_target_scales_and_final_stats=True,scope='Bounded wider QQ search selects the same actual prefix. Negative performance finding, not a necessity theorem.',seconds=time.monotonic()-start)
b.unlink();Path('work/6782_broad_pool_same_prefix_audit.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'])
