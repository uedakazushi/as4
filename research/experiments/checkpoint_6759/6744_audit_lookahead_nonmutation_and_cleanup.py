from pathlib import Path
import hashlib,json,time
started=time.monotonic()
a=Path('work/6738_global_L_target_lookahead_factorized.bin');b=Path('work/6742_basic_replay_of_lookahead_12_factorized.bin')
assert a.stat().st_size==b.stat().st_size
with a.open('rb')as f,b.open('rb')as g:
 while True:
  x,y=f.read(1024*1024),g.read(1024*1024);assert x==y,'LOOKAHEAD_CHANGED_NONSELECTED_MATRIX_STATE'
  if not x:break
m=json.loads(Path('work/6738_global_L_target_lookahead_report.json').read_text());n=json.loads(Path('work/6742_basic_replay_of_lookahead_12_report.json').read_text())
assert m['target_unit_scales']==n['target_unit_scales']and m['final_target_statistics']==n['final_target_statistics']and m['unit_pivots']==n['unit_pivots']==12
sha=hashlib.file_digest(a.open('rb'),'sha256').hexdigest();duplicate=dict(path=str(b),sha256=sha,bytes=b.stat().st_size);b.unlink()
# Discard only the completed exploratory branch with worse target fill, retaining
# source engine, input, prescribed pivots, final report, log and SHA for replay.
p=Path('work/6735_global_L_factorized_continuation_factorized.bin');discarded=dict(path=str(p),sha256=hashlib.file_digest(p.open('rb'),'sha256').hexdigest(),bytes=p.stat().st_size,reason='Regenerable completed nonadopted exploratory branch; 24 pivots, 185388 target terms, degrees31/32/30. No frozen input/witness.');p.unlink()
report=dict(status='PASS_ALL_COMPACT_BYTES_AND_EXPORT_SCALES_SERIAL_BASIC_MATCH_LOOKAHEAD_SAME_12_PIVOTS',all_saved_matrix_bytes_compared_directly=True,bytes=a.stat().st_size,sha256=sha,retained=str(a),duplicate_removed=duplicate,nonadopted_branch_removed=discarded,serial_basic_seconds=n['seconds'],serial_lookahead_seconds=m['seconds'],seconds=time.monotonic()-started,scope='Checks lookahead copies do not mutate Gaussian state; not independent coefficient arithmetic or necessity proof.')
Path('work/6744_lookahead_copy_audit_and_cleanup.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['bytes'],report['seconds'],flush=True)
