from pathlib import Path
import hashlib,json,subprocess,datetime,struct
p=Path('work/6703_global_L_forced_first_shear_pivot_residual.bin');source=Path('work/6698_global_L_QQ_preconditioned_source.bin');pivot=Path('work/6703_global_L_forced_first_shear_pivot_pivots.txt');report=Path('work/6703_global_L_forced_first_shear_pivot_report.json');code=Path('work/6691_global_nine_known_AS_unit_prefix.cpp')
r=json.loads(report.read_text());assert r['unit_pivots']==1 and r['stop']=='PRESCRIBED_PREFIX_COMPLETE'and r['initial_sources']==812 and r['residual_sources']==811
for f,expected in [(source,812),(p,811)]:
 with f.open('rb')as h:assert struct.unpack('<IIII',h.read(16))==(0x4153344B,0,expected,3)
assert not subprocess.check_output(['git','ls-files',str(p)])and subprocess.run(['git','check-ignore','-q',str(p)]).returncode==0
for root in ['research_inputs','code']:
 q=subprocess.run(['rg','-l','-F',p.name,root],capture_output=True,text=True);assert q.returncode==1
sha=lambda f:hashlib.file_digest(f.open('rb'),'sha256').hexdigest()
out=dict(status='CHECKED_PARKED_REGENERABLE_ONE_PIVOT_EXPLORATORY_BRANCH_CACHE_REMOVED',time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),path=str(p),bytes=p.stat().st_size,sha256=sha(p),retained_input=str(source),retained_input_sha256=sha(source),literal_pivots=str(pivot),literal_pivots_sha256=sha(pivot),report=str(report),report_sha256=sha(report),source_code=str(code),source_code_sha256=sha(code),regenerate_argv=['work/6691_global_nine_known_AS_unit_prefix',str(source),'work/6703_restored','120',str(pivot)],previous_actual_seconds=r['seconds'],reason='Parked older nine-unit branch with exactly one prescribed Gaussian pivot from retained original sheared source. Not the current13unit lineage and no frozen code/input references. All literal operators, source and parent binary retained.',frozen_formal_witnesses_unchanged=True)
Path('work/6961_removed_one_pivot_branch_cache.json').write_text(json.dumps(out,indent=2)+'\n');p.unlink();print(out['status'],out['bytes'])
