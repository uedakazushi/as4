from pathlib import Path
import hashlib,json,subprocess,datetime
p=Path('work/6774_mass_ordered_global_L_completion_factorized.bin.gz');assert p.exists()
assert not subprocess.check_output(['git','ls-files',str(p)])and subprocess.run(['git','check-ignore','-q',str(p)]).returncode==0
for root in ['research_inputs','code']:
 r=subprocess.run(['rg','-l','-F',p.name,root],capture_output=True,text=True);assert r.returncode==1,(p,r.stdout)
report=json.load(open('work/6774_mass_ordered_global_L_completion_report.json'))
r=dict(status='RECORDED_NONADOPTED_EXPLORATORY_STATE_BEFORE_CACHE_REMOVAL',time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),path=str(p),bytes=p.stat().st_size,sha256=hashlib.file_digest(p.open('rb'),'sha256').hexdigest(),regeneration_input='work/6762_actual_large_gzip_roundtrip_factorized.bin.gz',engine_source='work/6772_mass_ordered_automatic_completion_prefix.cpp',pivot_trace='work/6774_mass_ordered_global_L_completion_pivots.txt',all_four_literal_completion_events_retained=True,final_report=report,reason='Two paths reach323 rows. This path has338917 target terms vs356319, but uses1.380GB compressed vs1.316GB. No clear overall improvement; parked to preserve disk for a broader original-pool search. All actual completion-column integer identities/negatives passed. No independent full finite trace audit done on this parked branch. No frozen input or proof witness.',retained_verified_residual='work/6768_global_L_relative_bounded_auto_completion_factorized.bin.gz')
Path('work/6778_nonadopted_mass_ordered_cache_record.json').write_text(json.dumps(r,indent=2)+'\n');p.unlink();print('removed regenerable parked branch',r['bytes'])
