from pathlib import Path
import importlib.util,subprocess,json,time,os,signal,datetime
spec=importlib.util.spec_from_file_location('partition','work/4249_prepare_global_partition.py');module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
ROOT=Path('/workspace/as4');pid=149682;destination=ROOT/'work/4250_global_low_memory_groups';status=ROOT/'work/4253_low_memory_transition.json';terminated=False;paused=False
try:
 manifest=module.snapshot(pid,destination,True);paused=True
 status.write_text(json.dumps({'status':'FOUR_PARTITIONS_COPIED_OLD_JOB_PAUSED_BB_VALIDATION_PENDING','original_pid':pid,'snapshot':str(destination/'manifest.json'),'time':datetime.datetime.now(datetime.timezone.utc).isoformat()},indent=2)+'\n')
 checks=[]
 for group in range(4):
  wd=destination/('group'+str(group));args=[str(ROOT/'work/4232_low_memory_reconstruction'),str(ROOT/'work/4179_global_reconstruction_basis.bin'),str(wd/'unused_control.txt'),'--check',str(wd/'indices.txt')];run=subprocess.run(args,cwd=ROOT,text=True,capture_output=True,timeout=90,check=True);(wd/'blackbox_validation.txt').write_text(run.stdout+run.stderr);assert run.stdout.count('PASS_ALL_OUTPUTS_MONOMIAL_CACHE')==4;checks.append({'group':group,'checks':4,'outputs':152});print('PASS_PRODUCTION_GROUP_BB_VALIDATION',group,flush=True)
 record={'status':'ALL_FOUR_GROUP_SNAPSHOTS_AND_BB_CHECKS_VALID_OLD_JOB_TERMINATING','original_pid':pid,'snapshot':str(destination/'manifest.json'),'bb_checks':checks,'new_original_index_partition':[list(range(j,608,4))for j in range(4)],'saved_probe_min_nonzero':min(r['saved_probe_lines']for r in manifest['records']if r['saved_probe_lines']),'saved_probe_max':max(r['saved_probe_lines']for r in manifest['records']),'incomplete_trailing_bytes_dropped':sum(r['dropped_incomplete_trailing_bytes']for r in manifest['records']),'reason':'Observed approx12GiB original RSS with growing multivariate interpolation; preserve saved probes and halve simultaneous function count while using four CPU threads. No completed global QQ identity claimed.','time':datetime.datetime.now(datetime.timezone.utc).isoformat()};status.write_text(json.dumps(record,indent=2)+'\n')
 os.kill(pid,signal.SIGTERM);os.kill(pid,signal.SIGCONT);paused=False
 for repeat in range(100):
  p=Path('/proc/'+str(pid)+'/status')
  if not p.exists()or'\nState:\tZ'in p.read_text():terminated=True;break
  time.sleep(.1)
 assert terminated,'old research process did not terminate; do not launch duplicate full job'
 record['status']='VALIDATED_PARTITION_TRANSITION_OLD_JOB_TERMINATED_READY_TO_RUN_TWO_GROUPS';record['original_job_terminated']=True;status.write_text(json.dumps(record,indent=2)+'\n');print(record['status'],record['saved_probe_min_nonzero'],record['saved_probe_max'],flush=True)
finally:
 if paused:
  try:os.kill(pid,signal.SIGCONT)
  except ProcessLookupError:pass
