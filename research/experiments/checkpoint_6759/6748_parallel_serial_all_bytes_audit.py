from pathlib import Path
import hashlib,json,time
started=time.monotonic();base='work/6738_global_L_target_lookahead';par='work/6747_parallel_prescribed_lookahead_12'
a=Path(base+'_factorized.bin');b=Path(par+'_factorized.bin');assert a.stat().st_size==b.stat().st_size
with a.open('rb')as f,b.open('rb')as g:
 while True:
  x,y=f.read(1048576),g.read(1048576);assert x==y,'PARALLEL_SERIAL_EXACT_COMPACT_BYTES_DIFFER'
  if not x:break
m=json.loads(Path(base+'_report.json').read_text());n=json.loads(Path(par+'_report.json').read_text())
for key in ['target_unit_scales','final_target_statistics','unit_pivots','residual_sources','residual_rows']:assert m[key]==n[key],key
record=dict(path=str(b),bytes=b.stat().st_size,sha256=hashlib.file_digest(b.open('rb'),'sha256').hexdigest());b.unlink()
r=dict(status='PASS_PARALLEL_SERIAL_ALL_ACTUAL_COMPACT_BYTES_12_PIVOTS_AND_ALL_TARGET_EXPORT_SCALES',compared_columns=n['residual_sources']+n['targets'],all_actual_bytes_compared=True,retained=str(a),removed_exact_duplicate=record,thread_count=4,source_row_adjacency_only_updated_serially=True,mutable_power_and_filter_caches_thread_local=True,seconds=time.monotonic()-started,scope='Exact serial/parallel agreement on this 12-pivot prefix. No target zero or global necessity claimed. Timings had competing jobs and are not controlled benchmarks.')
Path('work/6748_parallel_serial_all_bytes_audit.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['compared_columns'],r['seconds'])
