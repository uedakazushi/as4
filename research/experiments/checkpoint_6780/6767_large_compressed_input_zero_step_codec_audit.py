from pathlib import Path
import hashlib,json,time
start=time.monotonic();a=Path('work/6762_actual_large_gzip_roundtrip_factorized.bin.gz');b=Path('work/6766_global_L_automatic_completion_factorized.bin.gz');assert a.stat().st_size==b.stat().st_size
with a.open('rb')as f,b.open('rb')as g:
 while True:
  x,y=f.read(1048576),g.read(1048576);assert x==y,'ACTUAL_GZIP_INPUT_ZERO_STEP_BYTES_CHANGED'
  if not x:break
m=json.load(open('work/6762_actual_large_gzip_roundtrip_report.json'));n=json.load(open('work/6766_global_L_automatic_completion_report.json'));assert m['target_unit_scales']==n['target_unit_scales']and m['final_target_statistics']==n['final_target_statistics']and n['unit_pivots']==0 and n['stop']=='GLOBAL_NUMERATOR_SIZE_LIMIT_PARTIAL_VALID_PREFIX'
r=dict(status='PASS_FULL_ACTUAL_LARGE_GZIP_INPUT_ZERO_STEP_OUTPUT_ALL_COMPRESSED_BYTES_IDENTICAL',retained=str(a),removed_duplicate=str(b),compressed_bytes=a.stat().st_size,compressed_sha256=hashlib.file_digest(a.open('rb'),'sha256').hexdigest(),all_actual_compressed_bytes_compared_directly=True,all_target_export_scales_and_final_statistics_equal=True,zero_pivots_due_to_old_12million_term_guard_not_mathematical_failure=True,initial_actual_unknown_numerator_terms=35733374,scope='Lossless large-input codec only. Old guard revised to initial mass plus 50 percent for new run6768.',seconds=time.monotonic()-start)
b.unlink();Path('work/6767_large_compressed_input_zero_step_codec_audit.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'])
