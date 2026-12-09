from pathlib import Path
import subprocess,json,time,hashlib,datetime,os
ROOT=Path('/workspace/as4');base=ROOT/'work/4250_global_low_memory_groups';manifest=json.loads((base/'manifest.json').read_text());assert len(manifest['records'])==608;binary=ROOT/'work/4232_low_memory_reconstruction';matrix=ROOT/'work/4179_global_reconstruction_basis.bin';assert binary.is_file()and matrix.is_file()
active={};pending=list(range(4));done={};start=time.monotonic();last=-100
statefile=ROOT/'work/4252_low_memory_groups_runtime.json'
def status():
 rows=[]
 for group,(p,stream)in active.items():
  pid=p.pid;rss=0
  try:
   for line in Path('/proc/'+str(pid)+'/status').read_text().splitlines():
    if line.startswith('VmRSS:'):rss=int(line.split()[1]);break
  except FileNotFoundError:pass
  rows.append({'group':group,'pid':pid,'RSS_KiB':rss})
 state={'status':'RUNNING_SUBSET_PROPOSALS_NOT_QQ_PROOF','time_UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'active':rows,'pending':pending,'finished':done,'seconds':time.monotonic()-start};statefile.write_text(json.dumps(state,indent=2)+'\n');print('LOW_MEMORY_RECONSTRUCTION_STATUS',json.dumps(state,separators=(',',':')),flush=True)
while pending or active:
 while pending and len(active)<2:
  group=pending.pop(0);wd=base/('group'+str(group));assert (wd/'ff_save').is_dir();stream=(wd/'reconstruction.txt').open('w');args=[str(binary),str(matrix),str(wd/'coefficients.txt'),'--resume',str(wd/'indices.txt')];p=subprocess.Popen(args,cwd=wd,stdout=stream,stderr=subprocess.STDOUT);active[group]=(p,stream);print('STARTED_LOW_MEMORY_GROUP',group,p.pid,flush=True)
 for group,(p,stream)in list(active.items()):
  rc=p.poll()
  if rc is None:continue
  stream.close();done[group]={'exit_code':rc,'pid':p.pid};del active[group];print('FINISHED_LOW_MEMORY_GROUP',group,rc,flush=True)
 if time.monotonic()-last>=20:status();last=time.monotonic()
 if active:time.sleep(.5)
status()
assert len(done)==4 and all(r['exit_code']==0 for r in done.values()),'some groups failed; saved states preserved'
functions=[None]*608;counts=[]
for group in range(4):
 wd=base/('group'+str(group));indices=list(map(int,(wd/'indices.txt').read_text().split()));lines=[s.strip()for s in (wd/'coefficients.txt').read_text().splitlines()if s.strip()];assert len(indices)==len(lines)==152
 for i,line in zip(indices,lines):
  assert functions[i]is None and line.endswith(';');functions[i]=line
 counts.append(len(lines))
assert all(functions);output=ROOT/'work/4252_global_witness_coefficients.txt';assert not output.exists();temporary=output.with_suffix('.tmp');temporary.write_text('\n'.join(functions)+'\n');os.replace(temporary,output)
report={'status':'ALL608_SUBSET_RATIONAL_PROPOSALS_RETURNED_NOT_QQ_IDENTITY_PROOF','counts':counts,'output':str(output),'sha256':hashlib.sha256(output.read_bytes()).hexdigest(),'seconds':time.monotonic()-start,'finished':done};(ROOT/'work/4252_low_memory_reconstruction_returned.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
